# run.jl — PPNRun, the single entry point to a nuppn output directory.
#
# One lazy handle over a run folder: it discovers the available cycles up front
# but only reads (and caches) an abundance vector, flux file, the time series,
# the network or the input decks when you ask for them.

"""
    PPNRun(dir)

A handle to a single-zone `nuppn` run.  `dir` may be the run folder itself or a
parent that contains a `ppn/` subfolder; whichever holds the `iso_massf*.DAT`
files (or, for a decay-mode run, just `iso_massfdecay.DAT`) is used.  Reads are lazy and cached.

Works the same on a run packed by `tools/pack_run.jl` (only the first and last
`iso_massf` kept, fluxes in `flux.h5`): `cycles` still lists every printed
cycle, abundances for a cycle without its `iso_massf` file come from
`x-time.dat`, and fluxes come from `flux.h5`.

Accessors: [`abundances`](@ref)`(run, cycle | :initial | :final | :decay)`,
[`fluxes`](@ref)`(run, cycle)`, [`xtime`](@ref)`(run)`, [`network`](@ref)`(run)`,
[`inputs`](@ref)`(run)`.
"""
struct PPNRun
    dir::String
    cycles::Vector{Int}
    _abund::Dict{Int,Abundances}
    _flux::Dict{Int,DataFrame}
    _cache::Dict{Symbol,Any}
end

const _ISO_RE = r"^iso_massf(\d+)\.DAT$"i

# a decay-mode run writes only iso_massfdecay.DAT, no numbered cycles
_has_output(d) = isdir(d) && any(f -> occursin(_ISO_RE, f) || f == "iso_massfdecay.DAT", readdir(d))

function _resolve_dir(dir)
    _has_output(dir) && return dir
    sub = joinpath(dir, "ppn")
    _has_output(sub) && return sub
    return dir
end

function _discover_cycles(dir)
    cycles = Int[]
    isdir(dir) || return cycles
    for f in readdir(dir)
        m = match(_ISO_RE, f)
        m === nothing || push!(cycles, parse(Int, m.captures[1]))
    end
    # a packed run keeps only its first/last iso_massf; flux.h5 remembers the rest
    h5 = joinpath(dir, FLUX_H5_NAME)
    isfile(h5) && union!(cycles, flux_h5_cycles(h5))
    return sort!(cycles)
end

function PPNRun(dir::AbstractString)
    resolved = _resolve_dir(String(dir))
    cycles = _discover_cycles(resolved)
    return PPNRun(resolved, cycles, Dict{Int,Abundances}(), Dict{Int,DataFrame}(), Dict{Symbol,Any}())
end

function Base.show(io::IO, run::PPNRun)
    print(io, "PPNRun(\"", run.dir, "\", ", length(run.cycles), " cycles")
    isempty(run.cycles) || print(io, " ", first(run.cycles), "–", last(run.cycles))
    print(io, ")")
end

_cycle_path(run, cycle) = joinpath(run.dir, string("iso_massf", lpad(cycle, 5, '0'), ".DAT"))
_flux_path(run, cycle) = joinpath(run.dir, string("flux_", lpad(cycle, 5, '0'), ".DAT"))

function _resolve_cycle(run::PPNRun, cycle::Symbol)
    isempty(run.cycles) && throw(ArgumentError("run has no cycles: $(run.dir)"))
    cycle === :final && return last(run.cycles)
    cycle === :initial && return first(run.cycles)
    throw(ArgumentError("unknown cycle selector :$cycle (use :initial, :final or :decay)"))
end

"""
    abundances(run, cycle) -> Abundances

`cycle` is a cycle number, `:initial`/`:final` for the first/last available
cycle, or `:decay` to read `iso_massfdecay.DAT` from the run directory.  A cycle
with no `iso_massfNNNNN.DAT` (e.g. in a packed run) is read from `x-time.dat`.
"""
function abundances(run::PPNRun, cycle::Integer)
    get!(run._abund, Int(cycle)) do
        path = _cycle_path(run, cycle)
        isfile(path) && return read_abundances(path)
        isfile(joinpath(run.dir, "x-time.dat")) && cycle in xtime(run).cycle &&
            return Abundances(xtime(run), cycle)
        throw(ArgumentError(
            "cycle $cycle not found ($path, nor in x-time.dat); available: $(run.cycles)"))
    end
end

function abundances(run::PPNRun, cycle::Symbol)
    if cycle === :decay
        return get!(run._cache, :decay) do
            path = joinpath(run.dir, "iso_massfdecay.DAT")
            isfile(path) || throw(ArgumentError("no iso_massfdecay.DAT in $(run.dir)"))
            read_abundances(path)
        end
    end
    return abundances(run, _resolve_cycle(run, cycle))
end

"""
    fluxes(run, cycle) -> DataFrame

Reaction fluxes for `cycle` (a number or `:final`/`:initial`), from
`flux_NNNNN.DAT` or, in a packed run, from `flux.h5`.
"""
function fluxes(run::PPNRun, cycle::Integer)
    get!(run._flux, Int(cycle)) do
        path = _flux_path(run, cycle)
        isfile(path) && return read_fluxes(path)
        has_fluxes(run, cycle) || throw(ArgumentError(
            "flux file for cycle $cycle not found ($path, nor in $FLUX_H5_NAME)"))
        read_fluxes_h5(joinpath(run.dir, FLUX_H5_NAME), cycle)
    end
end
fluxes(run::PPNRun, cycle::Symbol) = fluxes(run, _resolve_cycle(run, cycle))

"""
    has_fluxes(run, cycle) -> Bool

Whether `cycle` has fluxes on disk, as a `flux_NNNNN.DAT` or inside `flux.h5`
(cycle 0 never does: dY/dt isn't written before the first integration step).
"""
function has_fluxes(run::PPNRun, cycle::Integer)
    isfile(_flux_path(run, cycle)) && return true
    h5 = joinpath(run.dir, FLUX_H5_NAME)
    isfile(h5) || return false
    return cycle in get!(() -> flux_h5_cycles(h5), run._cache, :flux_h5_cycles)
end

"The `x-time.dat` time series for the run (cached)."
function xtime(run::PPNRun)
    get!(run._cache, :xtime) do
        path = joinpath(run.dir, "x-time.dat")
        isfile(path) || throw(ArgumentError("no x-time.dat in $(run.dir)"))
        read_xtime(path)
    end
end

"The reaction `Network` for the run, from `networksetup.txt` (cached)."
function network(run::PPNRun)
    get!(run._cache, :network) do
        path = joinpath(run.dir, "networksetup.txt")
        isfile(path) || throw(ArgumentError("no networksetup.txt in $(run.dir)"))
        read_network(path)
    end
end

"The isotope database for the run, from `isotopedatabase.txt` (cached)."
function isotopedatabase(run::PPNRun)
    get!(run._cache, :isotopedatabase) do
        path = joinpath(run.dir, "isotopedatabase.txt")
        isfile(path) || throw(ArgumentError("no isotopedatabase.txt in $(run.dir)"))
        read_isotopedatabase(path)
    end
end

"The thermodynamic trajectory for the run, from `trajectory.input` (cached)."
function trajectory(run::PPNRun)
    get!(run._cache, :trajectory) do
        path = joinpath(run.dir, "trajectory.input")
        isfile(path) || throw(ArgumentError("no trajectory.input in $(run.dir)"))
        read_trajectory(path)
    end
end

"""
    inputs(run) -> NamedTuple

The parsed ppn input decks as `(frame, physics, solver)`; a group whose file is
absent is an empty `Dict`.
"""
function inputs(run::PPNRun)
    get!(run._cache, :inputs) do
        read_group(name) = begin
            path = joinpath(run.dir, name)
            isfile(path) ? read_namelist(path) : Dict{Symbol,Any}()
        end
        (frame = read_group("ppn_frame.input"),
         physics = read_group("ppn_physics.input"),
         solver = read_group("ppn_solver.input"))
    end
end
