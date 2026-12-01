# build_sigma_sweep.jl — build ±Nσ rate-uncertainty sweeps (one reaction at a time) for one or
# more starlib_option values, from a single compiled template ppn/ run directory.
#
# 2026-11-14: rewritten to use nuppn's own rate-uncertainty inputs (physics/source/rate_uncertainty.F90)
# instead of rewriting a copy of the STARLIB data file for every run. The old version is kept in
# ../tools_backup_2026-11-14_pre_rate_sigma/. A σ run now only differs from its baseline by
#
#     rate_sigma_index(1) = <networksetup.txt row>,  rate_sigma(1) = σ
#
# in ppn_physics.input, and nuppn multiplies that row's rate at every timestep by
#     STARLIB / ETR25 rows (STL01, STL02):  fu(T9)^σ           (the file's own tabulated f.u.)
#     NACRE I / II rows    (NACRR, NAC2R):  (High/Adopted)(T9)^σ  for σ > 0,
#                                           (Adopted/Low)(T9)^|σ| for σ < 0
# Everything else stays as before: same directory layout (<name>/baseline_opt<N>/ppn,
# <name>/run_<σ>sigma_opt<N>/ppn), so sweep_common.jl's sigma_variants reads both old and new sweeps.
# Differences:
#   * NACRE-sourced rows can now be swept with their own T-dependent limits (previously flat only).
#   * NPDATA is a plain symlink in every run (no shadow trees / rewritten rate files).
#   * one baseline per option, run first and shared: <out>/_baseline_opt<N>, and each reaction's
#     baseline_opt<N> is a symlink to it. Its networksetup.txt is used to resolve species tokens
#     to rows and to check that every swept row has tabulated uncertainties.
#   * after the runs, every σ run's rate_uncertainty_x.txt is checked: the requested row (and only
#     it, plus an isomer sibling that nuppn ties to it) must have x = σ.
# Flat factors (rate_index / rate_factor, base_factor^σ) are unchanged, for rows with no tabulated
# uncertainty (VITAL, JINA REACLIB, Iliadis 2001, weak rates, ...).

function usage()
    println("""
Usage:
  julia build_sigma_sweep.jl <template_dir> <out_dir>      --index N            [options]
  julia build_sigma_sweep.jl <template_dir> <out_dir_root> --index-file FILE    [options]
  julia build_sigma_sweep.jl <template_dir> <out_dir>      --reaction SPECIES,... [options]
  julia build_sigma_sweep.jl <template_dir> <out_dir_root> --reactions-file FILE  [options]
  julia build_sigma_sweep.jl <template_dir> <out_dir>      --rate-index N       [options]
  julia build_sigma_sweep.jl <template_dir> <out_dir_root> --rate-index-file FILE [options]

±Nσ sweep, one reaction at a time: a baseline plus one run per σ in --sigmas, for every
starlib_option in --options. Layout: <out>/<name>/baseline_opt<N>/ppn and
<out>/<name>/run_<σ>sigma_opt<N>/ppn (single-reaction forms: <out_dir>/... without <name>).

Tabulated uncertainties (nuppn's rate_sigma_index / rate_sigma, rate_uncertainty.F90):
  --index N               networksetup.txt row to sweep. Its source label must be STL01/STL02
                          (STARLIB f.u.) or NACRR/NAC2R (NACRE limits).
  --index-file FILE       one reaction per line, "name: index" (blank/# lines skipped).
  --reaction SPECIES,...  STARLIB species tokens, e.g. "p,f18,he4,o15" for 18F(p,a)15O. Resolved to
                          the one active STARLIB row with these reactants+products in the
                          baseline's networksetup.txt (an isomer branch resolves to the ground state;
                          nuppn gives the isomer sibling the same x).
  --reactions-file FILE   one reaction per line, "name: species1,species2,...".

Flat factor (ppn's rate_index / rate_factor, base_factor^σ, constant in T):
  --rate-index N, --rate-index-file FILE ("name: index")
  --base-factor F         flat factor uncertainty (default 10.0)

Options:
  --sigmas N,...          σ levels (default: -2,-1,1,2)
  --options N,...         starlib_option values (default: 1,2)
  --jobs N, -j N          ppn.exe runs in parallel (default: 4)
  --dry-run               build the directories, run nothing. Rows are then resolved/checked
                          against <template_dir>/networksetup.txt instead of a fresh baseline.
  --pack                  pack each finished run (see pack_run.jl)
  -h, --help              show this help

Examples:
  julia build_sigma_sweep.jl co_nova/ppn sweep_opt2 --index-file sweep_lists/opt2_index.txt --options 2 -j 8
  julia build_sigma_sweep.jl co_nova/ppn sweep_opt2_starlib --reactions-file sweep_lists/opt2_starlib.txt --options 2
  julia build_sigma_sweep.jl co_nova/ppn sweep_opt2_flat --rate-index-file fu_1.3.txt --base-factor 1.3 --options 2
""")
end

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS) && ARGS[1] in ("-h", "--help")
    usage(); exit(0)
end

include(joinpath(@__DIR__, "run_parallel.jl"))
include(joinpath(@__DIR__, "namelist_utils.jl"))

using Printf
import NuGridJl
using NuGridJl: read_network, Network, Reaction, Isotope, element_symbol

const TABULATED_SOURCES = Set(["STL01", "STL02", "NACRR", "NAC2R"])
const STARLIB_SOURCES = Set(["STL01", "STL02"])
const _STALE_OUTPUT_RE = r"^(iso_massf.*\.DAT|flux_.*\.DAT|flux\.h5.*|x-time\.dat|OUT|fort\.6|run\.log|rate_uncertainty_x\.txt)$"i
# inputs this tool sets itself; a template that already sets them would silently change every run
const _OWN_KEYS_RE = r"^\s*(rate_sigma_index|rate_sigma|rate_index|rate_factor|factor_uncertainty_mc|factor_uncertainty_mc_seed|starlib_mc_rfac)\b"i

# ---------------------------------------------------------------------------
# run directories
# ---------------------------------------------------------------------------

function _find_npdata_dir(template_dir::AbstractString)
    for candidate in (joinpath(template_dir, "NPDATA"), joinpath(template_dir, "..", "NPDATA"))
        (islink(candidate) || isdir(candidate)) && return realpath(candidate)
    end
    throw(ArgumentError("no NPDATA directory found at or above $template_dir"))
end

function check_template(template_dir::AbstractString)
    isfile(joinpath(template_dir, "ppn.exe")) || throw(ArgumentError("no ppn.exe in $template_dir"))
    for (k, l) in enumerate(readlines(joinpath(template_dir, "ppn_physics.input")))
        occursin(_OWN_KEYS_RE, l) && throw(ArgumentError(
            "template ppn_physics.input line $k already sets a rate variation, remove it first: $l"))
    end
end

"""
    copy_ppn_files!(template_dir, dest_ppn_dir)

Copy every file/directory of `template_dir` into `dest_ppn_dir` except `NPDATA` and stale output.
`ppn.exe` is symlinked (every variant here is a runtime input, no recompilation).
"""
function copy_ppn_files!(template_dir::AbstractString, dest_ppn_dir::AbstractString)
    mkpath(dest_ppn_dir)
    for name in readdir(template_dir)
        name == "NPDATA" && continue
        occursin(_STALE_OUTPUT_RE, name) && continue
        src = joinpath(template_dir, name)
        dst = joinpath(dest_ppn_dir, name)
        ispath(dst) && rm(dst; recursive = true, force = true)
        if name == "ppn.exe"
            symlink(realpath(src), dst)
        elseif islink(src)
            symlink(readlink(src), dst)
        else
            cp(src, dst; force = true)
        end
    end
end

"""
    build_run!(template_dir, run_dir, option; settings = Pair[]) -> ppn dir

`run_dir/ppn` from the template with `starlib_option = option` plus `settings` (namelist
`name => value` pairs, e.g. `"rate_sigma_index(1)" => 340`), and `run_dir/NPDATA` a symlink to the
shared NPDATA.
"""
function build_run!(template_dir::AbstractString, run_dir::AbstractString, option::Integer;
                    settings::Vector{<:Pair} = Pair{String,Any}[])
    ppn_dir = joinpath(run_dir, "ppn")
    copy_ppn_files!(template_dir, ppn_dir)
    dest_npdata = joinpath(run_dir, "NPDATA")
    ispath(dest_npdata) && rm(dest_npdata; recursive = true, force = true)
    symlink(_find_npdata_dir(template_dir), dest_npdata)
    physics_input = joinpath(ppn_dir, "ppn_physics.input")
    text = update_namelist(read(physics_input, String), ["starlib_option" => option])
    isempty(settings) || (text = insert_namelist_lines(text, settings))
    write(physics_input, text)
    return ppn_dir
end

"""
    insert_namelist_lines(text, settings) -> String

Insert `name = value` lines just before the namelist's closing `/` (for array elements such as
`rate_sigma_index(1)`, which `update_namelist` does not match).
"""
function insert_namelist_lines(text::AbstractString, settings::Vector{<:Pair})
    lines = split(text, '\n')
    k = findfirst(l -> strip(l) == "/", lines)
    k === nothing && throw(ArgumentError("no namelist terminator '/' in ppn_physics.input"))
    new = ["        $(key) = $(value)" for (key, value) in settings]
    return join(vcat(lines[1:k-1], new, lines[k:end]), '\n')
end

"""
    build_flat_factor_run!(template_dir, run_dir, option; factor_spec = nothing) -> ppn dir

Kept for build_baselines.jl / build_factor_sweep.jl: a run with a flat `rate_index`/`rate_factor`
(`factor_spec = (index = N, value = F)`), or an unmodified one (`nothing`).
"""
build_flat_factor_run!(template_dir::AbstractString, run_dir::AbstractString, option::Integer;
                       factor_spec::Union{Nothing,NamedTuple} = nothing) =
    build_run!(template_dir, run_dir, option;
               settings = factor_spec === nothing ? Pair{String,Any}[] : flat_settings(factor_spec.index, factor_spec.value))

sigma_settings(row::Integer, sigma::Real) =["rate_sigma_index(1)" => row, "rate_sigma(1)" => fortran_double(sigma)]
flat_settings(row::Integer, factor::Real) = ["rate_index(1)" => row, "rate_factor(1)" => fortran_double(factor)]

"Directory-name fragment for a σ level (`1` -> `\"1sigma\"`, `-2` -> `\"-2sigma\"`)."
sigma_label(sigma::Real) = string(isinteger(sigma) ? Int(sigma) : sigma) * "sigma"

# ---------------------------------------------------------------------------
# reaction resolution and checks
# ---------------------------------------------------------------------------

function starlib_token(iso::Isotope)
    (iso.Z, iso.A) == (1, 1) && return "p"
    (iso.Z, iso.A) == (0, 1) && return "n"
    (iso.Z, iso.A) == (1, 2) && return "d"
    (iso.Z, iso.A) == (1, 3) && return "t"
    return lowercase(element_symbol(iso.Z)) * string(iso.A)
end

# STARLIB's own 26Al spellings: al-6 = ground state, al*6 = isomer
_normalise_token(t::AbstractString) = (t = lowercase(strip(t)); t == "al-6" ? "al26" : t == "al*6" ? "al26" : t)

reaction_tokens(r::Reaction) = sort([starlib_token(i) for i in vcat(r.reactants, r.products) if i.A > 0])

"""
    resolve_species(net, species) -> Int

The networksetup row of the one active STARLIB reaction whose reactants + products are `species`
(STARLIB tokens, order-free). Isomer branches (same tokens, products differ only in isomeric state)
resolve to the ground-state row.
"""
function resolve_species(net::Network, species::Vector{String})
    want = sort(_normalise_token.(species))
    hits = [r for r in net.reactions if r.active && r.source in STARLIB_SOURCES && reaction_tokens(r) == want]
    length(hits) > 1 && (hits = filter(r -> all(i -> i.isomer == 0, r.products), hits))
    length(hits) == 1 || throw(ArgumentError(
        "species $(join(species, ',')): expected 1 active STARLIB row, found $(length(hits))" *
        (isempty(hits) ? "" : " (rows $(join([r.index for r in hits], ", ")))")))
    return only(hits).index
end

function check_row(net::Network, name::AbstractString, row::Integer; tabulated::Bool)
    r = findfirst(x -> x.index == row, net.reactions)
    r === nothing && throw(ArgumentError("$name: row $row is not in networksetup.txt"))
    rr = net.reactions[r]
    rr.active || throw(ArgumentError("$name: row $row is switched off (F) in this network"))
    if tabulated && !(rr.source in TABULATED_SOURCES)
        throw(ArgumentError("$name: row $row comes from $(rr.source), which has no tabulated uncertainty " *
                            "(only $(join(sort(collect(TABULATED_SOURCES)), '/')) do). Sweep it with " *
                            "--rate-index-file / --base-factor instead, or switch its VITAL row off."))
    end
    return rr
end

"""
    check_x_file(ppn_dir, row, sigma) -> Bool

Whether nuppn's rate_uncertainty_x.txt in `ppn_dir` lists `row` with x = `sigma`, and nothing
else except rows tied to it as isomer siblings ("shared with row <row>").
"""
function check_x_file(ppn_dir::AbstractString, row::Integer, sigma::Real)
    path = joinpath(ppn_dir, "rate_uncertainty_x.txt")
    isfile(path) || return false
    seen = false
    for l in eachline(path)
        startswith(l, "#") && continue
        t = split(l)
        r = parse(Int, t[1])
        m = match(r"\s(-?\d\.\d+E[+-]\d+)\s", l)
        x = m === nothing ? NaN : parse(Float64, m.captures[1])
        if r == row
            seen = isapprox(x, sigma; atol = 1e-8)
        elseif !(occursin("shared with row $row", l) && isapprox(x, sigma; atol = 1e-8))
            return false
        end
    end
    return seen
end

# ---------------------------------------------------------------------------
# sweeps
# ---------------------------------------------------------------------------

"""
    build_sweeps(template_dir, out_dir, entries; mode, single, sigmas, options, base_factor,
                 jobs, dry_run, pack) -> Vector{String}

`entries` is a vector of `name => spec`, spec a networksetup row (`mode = :index` or `:flat`) or
STARLIB species tokens (`mode = :species`). `single = true` puts the runs directly under `out_dir`
(one reaction). Per option: the shared baseline is built and run first, rows are resolved/checked
against its networksetup.txt, then all σ runs of all reactions are built and run in one parallel
pool, and (sigma modes) their rate_uncertainty_x.txt files are checked.
"""
function build_sweeps(template_dir::AbstractString, out_dir::AbstractString, entries::Vector{<:Pair};
                      mode::Symbol, single::Bool = false, sigmas::Vector{<:Real} = [-2, -1, 1, 2],
                      options::Vector{<:Integer} = [1, 2], base_factor::Real = 10.0,
                      jobs::Integer = 4, dry_run::Bool = false, pack::Bool = false)
    check_template(template_dir)
    single && length(entries) != 1 && throw(ArgumentError("single = true needs exactly one reaction"))
    rdir(name) = single ? out_dir : joinpath(out_dir, name)
    built = String[]
    for option in options
        # 1. shared baseline
        base = joinpath(out_dir, "_baseline_opt$option")
        push!(built, build_run!(template_dir, base, option))
        if !dry_run
            ok = run_parallel([joinpath(base, "ppn")]; jobs = 1, pack)
            all(last, ok) || error("baseline run failed: $base/ppn")
        end
        setup = dry_run ? joinpath(template_dir, "networksetup.txt") : joinpath(base, "ppn", "networksetup.txt")
        dry_run && @warn "dry run: rows are checked against the template's networksetup.txt" setup
        net = read_network(setup)

        # 2. rows
        rows = Dict{String,Int}()
        for (name, spec) in entries
            row = mode == :species ? resolve_species(net, spec) : Int(spec)
            rr = check_row(net, name, row; tabulated = mode != :flat)
            rows[name] = row
            @printf("  opt%d  %-18s row %6d  %-5s  %s\n", option, name, row, rr.source, NuGridJl.label(rr))
        end

        # 3. σ runs of every reaction, one pool
        sigma_dirs = Tuple{String,Int,Float64}[]
        for (name, _) in entries
            d = rdir(name)
            mkpath(d)
            link = joinpath(d, "baseline_opt$option")
            ispath(link) && rm(link; recursive = true, force = true)
            symlink(relpath(base, d), link)
            for sigma in sigmas
                settings = mode == :flat ? flat_settings(rows[name], base_factor^sigma) : sigma_settings(rows[name], sigma)
                p = build_run!(template_dir, joinpath(d, "run_$(sigma_label(sigma))_opt$option"), option; settings)
                push!(built, p); push!(sigma_dirs, (p, rows[name], Float64(sigma)))
            end
        end
        dry_run && continue
        results = run_parallel(first.(sigma_dirs); jobs, pack)
        failed = [dir for (dir, ok) in results if !ok]
        isempty(failed) || @warn "some σ runs failed" failed

        # 4. did nuppn apply what was asked?
        if mode != :flat
            bad = [p for (p, row, s) in sigma_dirs if !(p in failed) && !check_x_file(p, row, s)]
            isempty(bad) || @warn "rate_uncertainty_x.txt does not show the requested x in" bad
        end
    end
    return built
end

"Parse `name: value` lines (blank lines and # comments skipped); `parse_value` converts the value text."
function read_list_file(path::AbstractString, parse_value)
    out = Pair{String,Any}[]
    for line in eachline(path)
        line = strip(line)
        (isempty(line) || startswith(line, "#")) && continue
        occursin(':', line) || throw(ArgumentError("malformed line in $path (expected \"name: value\"): $line"))
        name, value = split(line, ':'; limit = 2)
        push!(out, String(strip(name)) => parse_value(strip(value)))
    end
    isempty(out) && throw(ArgumentError("no reactions found in $path"))
    return out
end

"`name: index` list (kept for build_factor_sweep.jl)."
read_flat_factor_reactions_file(path::AbstractString) = [String(n) => Int(i) for (n, i) in read_list_file(path, s -> parse(Int, s))]

parse_species(s) = String.(strip.(split(s, ',')))
parse_int_list(text::AbstractString) = [parse(Int, strip(s)) for s in split(text, ',') if !isempty(strip(s))]
parse_real_list(text::AbstractString) = [parse(Float64, strip(s)) for s in split(text, ',') if !isempty(strip(s))]

if abspath(PROGRAM_FILE) == (@__FILE__)
    let jobs = 4, dry_run = false, pack = false, base_factor = 10.0,
        sigmas = Float64[-2, -1, 1, 2], options = Int[1, 2], positional = String[], i = 1, given = Pair{String,String}[]

        isempty(ARGS) && (usage(); exit(0))
        value(i) = (i == length(ARGS) && error("$(ARGS[i]) requires a value"); ARGS[i + 1])
        while i <= length(ARGS)
            a = ARGS[i]
            if a in ("-h", "--help")
                usage(); exit(0)
            elseif a in ("--index", "--index-file", "--reaction", "--reactions-file", "--rate-index", "--rate-index-file")
                push!(given, a => value(i)); i += 2
            elseif a == "--base-factor"
                base_factor = parse(Float64, value(i)); i += 2
            elseif a == "--sigmas"
                sigmas = parse_real_list(value(i)); i += 2
            elseif a == "--options"
                options = parse_int_list(value(i)); i += 2
            elseif a in ("--jobs", "-j")
                jobs = parse(Int, value(i)); i += 2
            elseif a == "--dry-run"
                dry_run = true; i += 1
            elseif a == "--pack"
                pack = true; i += 1
            elseif startswith(a, "-")
                println(stderr, "Unknown option: $a\n"); usage(); exit(1)
            else
                push!(positional, a); i += 1
            end
        end
        if length(positional) != 2 || length(given) != 1
            println(stderr, "Expected <template_dir> <out_dir> and exactly one of --index, --index-file, --reaction, " *
                            "--reactions-file, --rate-index, --rate-index-file.\n")
            usage(); exit(1)
        end
        template_dir, out_dir = positional
        flag, v = only(given)
        mode, single, entries =
            flag == "--index"           ? (:index, true, ["row$v" => parse(Int, v)]) :
            flag == "--index-file"      ? (:index, false, read_list_file(v, s -> parse(Int, s))) :
            flag == "--reaction"        ? (:species, true, [replace(v, ',' => '_') => parse_species(v)]) :
            flag == "--reactions-file"  ? (:species, false, read_list_file(v, parse_species)) :
            flag == "--rate-index"      ? (:flat, true, ["row$v" => parse(Int, v)]) :
                                          (:flat, false, read_list_file(v, s -> parse(Int, s)))
        built = build_sweeps(template_dir, out_dir, entries; mode, single, sigmas, options, base_factor, jobs, dry_run, pack)
        println(length(built), " run(s) built under ", out_dir)
    end
end
