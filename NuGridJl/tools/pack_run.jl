# pack_run.jl — shrink finished ppn runs on disk without losing anything
# NuGridJl reads.
#
# A nova trajectory run writes an iso_massfNNNNN.DAT + flux_NNNNN.DAT pair every
# `print_cycles` (20) cycles: ~85 MB per run, ~80% of it flux files. ppn's
# single-zone frame has no HDF5 output (only the multi-zone mppnp frame does,
# through NuGrid's SE library, and it never stores fluxes), so this packs a
# run *after* it finishes:
#
#   flux_NNNNN.DAT      -> one compressed flux.h5 (layout: src/io_flux_h5.jl),
#                          verified value-for-value before any .DAT is deleted
#   iso_massfNNNNN.DAT  -> only the first and last kept; every other cycle is
#                          already in x-time.dat (all species, every cycle, same
#                          ES12.5 precision), which is checked value-for-value
#                          against each file before it's deleted
#   x-time.dat, iso_massfdecay.DAT, inputs  -> untouched
#
# NuGridJl's PPNRun reads a packed run exactly like an unpacked one (fluxes from
# flux.h5, abundances from x-time.dat), so notebooks don't change. Keeping the
# first and last iso_massf means build_decay_sweep.jl's run discovery and its
# final-abundance input keep working.
#
# Not part of the NuGridJl package: it deletes files, and NuGridJl only ever
# reads finished output.
#
# Usage:
#   julia --project=<path to NuGridJl> tools/pack_run.jl <path>... [options]

function usage()
    println("""
Usage:
  julia pack_run.jl <path>... [options]

Pack every finished ppn run found under each <path> (a run directory, its ppn/
subfolder, or any tree of runs such as a whole sweep): flux_*.DAT -> flux.h5,
and all but the first/last iso_massf*.DAT removed (their data is in
x-time.dat). Every value is checked against the original files before
anything is deleted; a run that fails a check is left untouched.

Runs that look unfinished (x-time.dat missing, or its last cycle doesn't match
the last iso_massf) are skipped, so this is safe to point at a sweep that's
still running. Already-packed runs are skipped too.

Options:
  --dry-run          Report what would be packed and the space saved; change nothing
  --keep-all-iso     Pack fluxes only; leave every iso_massf*.DAT in place
  --deflate N        HDF5 deflate level 0-9 (default: 6)
  -h, --help         Show this help

Run with several threads to pack a tree faster:
  julia -t 8 --project=. tools/pack_run.jl ../../sweep_opt2_starlib
""")
end

if abspath(PROGRAM_FILE) == (@__FILE__) && (isempty(ARGS) || any(in(("-h", "--help")), ARGS))
    usage(); exit(0)
end

using NuGridJl
using HDF5
using Printf

const _FLUX_FILE_RE = r"^flux_(\d+)\.DAT$"
const _ISO_FILE_RE = r"^iso_massf(\d+)\.DAT$"
const _PARTICIPANT_NAMES = ("z_k1", "a_k1", "z_k3", "a_k3", "z_k5", "a_k5", "z_k7", "a_k7")

"Sorted `cycle => path` pairs for every file in `dir` matching `re`."
function _numbered_files(dir, re)
    out = Pair{Int,String}[]
    for f in readdir(dir)
        m = match(re, f)
        m === nothing || push!(out, parse(Int, m.captures[1]) => joinpath(dir, f))
    end
    return sort!(out; by = first)
end

"""
    write_flux_h5(path, flux_files; deflate = 6)

Pack `flux_files` (`cycle => flux_NNNNN.DAT` pairs) into one `flux.h5` at
`path`. Every file must list the same reactions in the same order (they do for
one run: the network is fixed at setup); throws otherwise.
"""
function write_flux_h5(path::AbstractString, flux_files::Vector{Pair{Int,String}}; deflate::Integer = 6)
    isempty(flux_files) && throw(ArgumentError("no flux files to pack"))
    tables = [NuGridJl.read_flux_table(p) for (_, p) in flux_files]
    ref = first(tables)
    nreac = length(ref.index)
    for (t, (c, p)) in zip(tables, flux_files)
        (t.index == ref.index && t.participants == ref.participants) || throw(ArgumentError(
            "reaction list in $p (cycle $c) differs from $(last(first(flux_files)))"))
    end
    # n_cycles x n_reactions (see src/io_flux_h5.jl for why cycles run fastest)
    rows(field) = reduce(vcat, (permutedims(getfield(t, field)) for t in tables))
    ncyc = length(tables)
    # cap chunks at ~4 MB so long runs (small print_cycles) still read quickly
    chunk = (ncyc, clamp(4_000_000 ÷ (8 * ncyc), 1, nreac))

    h5open(path, "w") do h
        attrs(h)["format"] = NuGridJl.FLUX_H5_FORMAT
        attrs(h)["format_version"] = 1
        attrs(h)["source"] = "ppn flux_NNNNN.DAT files, packed by NuGridJl tools/pack_run.jl"
        h["cycles"] = Int32.(first.(flux_files))
        r = create_group(h, "reactions")
        r["index"] = Int32.(ref.index)
        for (j, name) in enumerate(_PARTICIPANT_NAMES)
            r[name] = Int32.(ref.participants[:, j])
        end
        for field in (:flux, :energy, :timescale)
            h[String(field), chunk = chunk, shuffle = true, deflate = deflate] = rows(field)
        end
    end
    return path
end

"""
    verify_flux_h5(path, flux_files) -> Union{Nothing,String}

`nothing` if `flux.h5` at `path` reproduces every one of `flux_files` exactly
through NuGridJl's reader (all columns, every value); otherwise a message
naming the first mismatch.
"""
function verify_flux_h5(path::AbstractString, flux_files::Vector{Pair{Int,String}})
    flux_h5_cycles(path) == first.(flux_files) || return "cycle list differs"
    for (c, p) in flux_files
        isequal(read_fluxes_h5(path, c), read_fluxes(p)) || return "cycle $c differs from $(basename(p))"
    end
    return nothing
end

"""
    verify_iso_against_xtime(xt, iso_files) -> Union{Nothing,String}

`nothing` if every `iso_massfNNNNN.DAT` in `iso_files` has the same isotopes
and mass fractions as its cycle's row of `x-time.dat`; otherwise a message.
"""
function verify_iso_against_xtime(xt, iso_files::Vector{Pair{Int,String}})
    for (c, p) in iso_files
        c in xt.cycle || return "cycle $c not in x-time.dat"
        from_file = read_abundances(p)
        from_xt = Abundances(xt, c)
        Dict(zip(from_file.iso, from_file.X)) == Dict(zip(from_xt.iso, from_xt.X)) ||
            return "$(basename(p)) differs from x-time.dat cycle $c"
    end
    return nothing
end

_bytes(paths) = isempty(paths) ? 0 : sum(filesize, paths)

"Cycle number on the last data line of `x-time.dat`, read from the file's tail (`nothing` if none)."
function _last_xtime_cycle(path::AbstractString)
    open(path) do io
        seek(io, max(0, filesize(path) - 65_536))
        lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), "#"), readlines(io))
        isempty(lines) && return nothing
        return tryparse(Int, first(split(last(lines))))
    end
end

"""
    pack_run!(dir; dry_run = false, keep_all_iso = false, deflate = 6) -> NamedTuple

Pack one run (`dir` or `dir/ppn`). Returns `(dir, status, message,
bytes_before, bytes_after)` with `status` one of `:packed`, `:would_pack`
(dry run), `:already_packed`, `:skipped` (unfinished run or nothing to do) or
`:failed` (a check failed; nothing was deleted).
"""
function pack_run!(dir::AbstractString; dry_run::Bool = false, keep_all_iso::Bool = false,
                   deflate::Integer = 6)
    ppn = isdir(joinpath(dir, "ppn")) ? joinpath(dir, "ppn") : String(dir)
    result(status, msg, before = 0, after = before) =
        (dir = ppn, status = status, message = msg, bytes_before = before, bytes_after = after)

    flux_files = _numbered_files(ppn, _FLUX_FILE_RE)
    iso_files = _numbered_files(ppn, _ISO_FILE_RE)
    xtime_path = joinpath(ppn, "x-time.dat")
    h5_path = joinpath(ppn, FLUX_H5_NAME)

    isempty(iso_files) && return result(:skipped, "no iso_massf*.DAT")
    isfile(xtime_path) || return result(:skipped, "no x-time.dat (unfinished run?)")
    last_cycle = first(last(iso_files))
    xt_last = _last_xtime_cycle(xtime_path)
    xt_last == last_cycle || return result(:skipped,
        "x-time.dat ends at cycle $xt_last but last iso_massf is $last_cycle (unfinished run?)")

    iso_to_remove = keep_all_iso || length(iso_files) <= 2 ? Pair{Int,String}[] : iso_files[2:end-1]
    removable = vcat(last.(flux_files), last.(iso_to_remove))
    isempty(removable) && return result(isfile(h5_path) ? :already_packed : :skipped, "nothing to pack")

    before = _bytes(removable)
    if dry_run
        # estimate flux.h5 from the ~17x compression measured on nova runs
        estimate = round(Int, _bytes(last.(flux_files)) / 17)
        return result(:would_pack, "$(length(flux_files)) flux + $(length(iso_to_remove)) iso files",
                      before, estimate)
    end

    msg = isempty(iso_to_remove) ? nothing : verify_iso_against_xtime(read_xtime(xtime_path), iso_to_remove)
    msg === nothing || return result(:failed, msg, before)

    if !isempty(flux_files)
        first(last(flux_files)) == last_cycle ||
            return result(:skipped, "flux files don't reach the final cycle $last_cycle")
        partial = h5_path * ".partial"
        try
            write_flux_h5(partial, flux_files; deflate)
            msg = verify_flux_h5(partial, flux_files)
        catch err
            msg = sprint(showerror, err)
        end
        if msg !== nothing
            rm(partial; force = true)
            return result(:failed, msg, before)
        end
        mv(partial, h5_path; force = true)
    end

    foreach(rm, removable)
    after = isempty(flux_files) ? 0 : filesize(h5_path)
    return result(:packed, "$(length(flux_files)) flux + $(length(iso_to_remove)) iso files", before, after)
end

"""
    find_runs(root) -> Vector{String}

Every directory under `root` (`root` included) holding numbered
`iso_massfNNNNN.DAT` output, i.e. every finished or in-progress trajectory run.
Sorted for deterministic ordering.
"""
function find_runs(root::AbstractString)
    runs = String[]
    for (dir, _, files) in walkdir(root)
        any(f -> occursin(_ISO_FILE_RE, f), files) && push!(runs, dir)
    end
    return sort!(runs)
end

"""
    pack_tree(roots; dry_run = false, keep_all_iso = false, deflate = 6, verbose = true)

[`pack_run!`](@ref) every run under each of `roots`, across `Threads.nthreads()`
threads (start Julia with `-t N`). Returns the per-run results.
"""
function pack_tree(roots; dry_run::Bool = false, keep_all_iso::Bool = false,
                   deflate::Integer = 6, verbose::Bool = true)
    runs = reduce(vcat, (find_runs(r) for r in roots); init = String[])
    n = length(runs)
    results = Vector{Any}(undef, n)
    done = Threads.Atomic{Int}(0)
    print_lock = ReentrantLock()
    Threads.@threads :dynamic for i in 1:n
        r = try
            pack_run!(runs[i]; dry_run, keep_all_iso, deflate)
        catch err
            (dir = runs[i], status = :failed, message = sprint(showerror, err), bytes_before = 0, bytes_after = 0)
        end
        results[i] = r
        k = Threads.atomic_add!(done, 1) + 1
        verbose && lock(print_lock) do
            @printf("[%d/%d] %-14s %s  %s\n", k, n, r.status, r.dir, r.message)
        end
    end
    return results
end

_mb(b) = @sprintf("%.1f MB", b / 1e6)

function summarize(results)
    counts = Dict{Symbol,Int}()
    for r in results
        counts[r.status] = get(counts, r.status, 0) + 1
    end
    before = sum((r.bytes_before for r in results); init = 0)
    after = sum((r.bytes_after for r in results); init = 0)
    println()
    println(join(("$(v) $(k)" for (k, v) in sort!(collect(counts))), ", "))
    println("removed ", _mb(before), ", added ", _mb(after), ": saved ", _mb(before - after))
    for r in results
        r.status === :failed && println("FAILED  ", r.dir, "  ", r.message)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    let dry_run = false, keep_all_iso = false, deflate = 6, roots = String[], i = 1
        while i <= length(ARGS)
            a = ARGS[i]
            if a == "--dry-run"
                dry_run = true; i += 1
            elseif a == "--keep-all-iso"
                keep_all_iso = true; i += 1
            elseif a == "--deflate"
                i == length(ARGS) && error("--deflate requires a value")
                deflate = parse(Int, ARGS[i + 1]); i += 2
            elseif startswith(a, "-")
                println(stderr, "Unknown option: $a\n"); usage(); exit(1)
            else
                isdir(a) || (println(stderr, "Not a directory: $a"); exit(1))
                push!(roots, a); i += 1
            end
        end
        isempty(roots) && (usage(); exit(1))
        dry_run && println("dry run: nothing will be changed\n")
        results = pack_tree(roots; dry_run, keep_all_iso, deflate)
        summarize(results)
        any(r -> r.status === :failed, results) && exit(2)
    end
end
