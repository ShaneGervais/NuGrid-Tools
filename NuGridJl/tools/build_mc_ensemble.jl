# build_mc_ensemble.jl — Monte Carlo rate-uncertainty ensemble with nuppn's own sampler
# (factor_uncertainty_mc in ppn_physics.input, physics/source/rate_uncertainty.F90).
#
# Every sample run draws one x ~ N(0,1) per reaction row that has tabulated uncertainties
# (STARLIB/ETR25 f.u., NACRE I/II limits), fixed for the whole run, from its own seed; isomer branches
# share their x. nuppn writes the x it used to rate_uncertainty_x.txt in each run, so the ensemble can
# be analysed reaction by reaction (x vs final abundance, Iliadis et al. 2015-style correlations).
#
# Layout: <out_dir>/baseline_opt<N>/ppn (no variation) and <out_dir>/mc_<seed>_opt<N>/ppn.

function usage()
    println("""
Usage:
  julia build_mc_ensemble.jl <template_dir> <out_dir> --samples N [options]

Options:
  --samples N        number of Monte Carlo runs per option (required)
  --seed0 S          seed of the first run; run k uses seed S + k - 1 (default 1)
  --options N,...    starlib_option values (default: 2)
  --jobs N, -j N     ppn.exe runs in parallel (default: 4)
  --dry-run          build the directories, run nothing
  --pack             pack each finished run (see pack_run.jl)
  -h, --help         show this help

Example:
  julia build_mc_ensemble.jl co_nova/ppn mc_opt2 --samples 1000 --options 2 -j 16 --pack
""")
end

if abspath(PROGRAM_FILE) == (@__FILE__) && (isempty(ARGS) || ARGS[1] in ("-h", "--help"))
    usage(); exit(0)
end

include(joinpath(@__DIR__, "build_sigma_sweep.jl"))   # build_run!, check_template, run_parallel, ...

"""
    build_mc_ensemble(template_dir, out_dir; samples, seed0 = 1, options = [2], jobs = 4,
                      dry_run = false, pack = false) -> Vector{String}
"""
function build_mc_ensemble(template_dir::AbstractString, out_dir::AbstractString; samples::Integer,
                           seed0::Integer = 1, options::Vector{<:Integer} = [2], jobs::Integer = 4,
                           dry_run::Bool = false, pack::Bool = false)
    check_template(template_dir)
    seed0 > 0 || throw(ArgumentError("--seed0 must be > 0"))
    dirs = String[]
    for option in options
        push!(dirs, build_run!(template_dir, joinpath(out_dir, "baseline_opt$option"), option))
        for seed in seed0:(seed0 + samples - 1)
            push!(dirs, build_run!(template_dir, joinpath(out_dir, "mc_$(seed)_opt$option"), option;
                                   settings = ["factor_uncertainty_mc" => ".true.", "factor_uncertainty_mc_seed" => seed]))
        end
    end
    if !dry_run
        results = run_parallel(dirs; jobs, pack)
        failed = [dir for (dir, ok) in results if !ok]
        isempty(failed) || @warn "some Monte Carlo runs failed" failed
        nox = [d for d in dirs if occursin("/mc_", d) && !(d in failed) && !isfile(joinpath(d, "rate_uncertainty_x.txt"))]
        isempty(nox) || @warn "no rate_uncertainty_x.txt (was nuppn built with rate_uncertainty.F90?)" nox
    end
    return dirs
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    let samples = 0, seed0 = 1, options = Int[2], jobs = 4, dry_run = false, pack = false, positional = String[], i = 1
        value(i) = (i == length(ARGS) && error("$(ARGS[i]) requires a value"); ARGS[i + 1])
        while i <= length(ARGS)
            a = ARGS[i]
            if a == "--samples"
                samples = parse(Int, value(i)); i += 2
            elseif a == "--seed0"
                seed0 = parse(Int, value(i)); i += 2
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
        (length(positional) == 2 && samples > 0) || (usage(); exit(1))
        dirs = build_mc_ensemble(positional[1], positional[2]; samples, seed0, options, jobs, dry_run, pack)
        println(length(dirs), " run(s) built under ", positional[2])
    end
end
