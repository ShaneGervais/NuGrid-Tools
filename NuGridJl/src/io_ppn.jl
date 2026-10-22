# io_ppn.jl — readers for nuppn per-cycle text output.
#
# Covers the abundance vector (`iso_massfNNNNN.DAT` and the decay variant),
# reaction fluxes (`flux_NNNNN.DAT`), the `x-time.dat` time series, and the
# `iniab_*.dat` initial-abundance / `trajectory.input` input files.  Every reader
# returns a typed value, not a bag of parallel arrays.

const _ELESS_EXP_RE = r"^([-+]?(?:\d+\.?\d*|\.\d+))([-+]\d+)$"

"""
    tryparse_fortran(s) -> Union{Float64,Nothing}

Parse a Fortran real, tolerating `D`/`d` exponents (`\"1.00D-03\"` → `1.0e-3`)
and the E-less three-digit exponents Fortran's `ES` edit descriptor writes once
|exponent| > 99 (`\"1.87547-100\"` → `1.87547e-100`).  `nothing` if unparseable.
"""
function tryparse_fortran(s::AbstractString)
    v = tryparse(Float64, s)
    v === nothing || return v
    t = replace(strip(String(s)), r"[DdEe]" => "E")
    v = tryparse(Float64, t)
    v === nothing || return v
    m = match(_ELESS_EXP_RE, t)
    return m === nothing ? nothing : tryparse(Float64, m.captures[1] * "E" * m.captures[2])
end

"Parse a Fortran real (see [`tryparse_fortran`](@ref)); throws `ArgumentError` if unparseable."
function parse_fortran(s::AbstractString)
    v = tryparse_fortran(s)
    v === nothing && throw(ArgumentError("cannot parse $(repr(s)) as a Fortran real"))
    return v
end

# ---------------------------------------------------------------------------
# Abundances (iso_massf / iso_massfdecay)
# ---------------------------------------------------------------------------

"""
    Abundances

Mass fractions for one cycle: `cycle`, `time` (s), `t9` (GK) and `rho`
(g cm⁻³) from the file header, plus parallel `iso::Vector{Isotope}` and
`X::Vector{Float64}`.  Index by isotope — `ab[Isotope("26Al")]` or `ab["c12"]`
— to get a mass fraction (0.0 if the species is absent).
"""
struct Abundances
    cycle::Int
    time::Float64
    t9::Float64
    rho::Float64
    iso::Vector{Isotope}
    X::Vector{Float64}
end

function _match_float(line, key)
    m = match(Regex(key * raw"\s*=?\s*([-+]?[\d.]+(?:[DdEe][-+]?\d+)?)"), line)
    m === nothing ? nothing : parse_fortran(m.captures[1])
end

"""
    read_abundances(path) -> Abundances

Read one `iso_massf*.DAT` file (the decay file has an identical layout).  Uses the
numeric Z/A/ISOM columns, so isotope identity never depends on re-parsing the
trailing text label.
"""
function read_abundances(path::AbstractString)
    cycle = 0
    time = NaN; t9 = NaN; rho = NaN
    isos = Isotope[]
    X = Float64[]

    for raw in eachline(path)
        line = strip(raw)
        isempty(line) && continue

        if startswith(line, "#")
            if occursin("mod", line)
                m = match(r"mod\s+(-?\d+)", line)
                m !== nothing && (cycle = parse(Int, m.captures[1]))
                a = _match_float(line, "agej")
                a !== nothing && (time = a)
            elseif occursin("t9", line)
                v = _match_float(line, "t9"); v !== nothing && (t9 = v)
                v = _match_float(line, "rho"); v !== nothing && (rho = v)
            end
            continue
        end
        startswith(line, "H NUM") && continue

        parts = split(line)
        length(parts) < 6 && continue
        z = tryparse(Float64, parts[2]); z === nothing && continue
        a = tryparse(Float64, parts[3]); a === nothing && continue
        isom = tryparse(Float64, parts[4]); isom === nothing && continue
        x = tryparse(Float64, parts[5]); x === nothing && continue

        push!(isos, Isotope(Int(round(z)), Int(round(a)), max(Int(round(isom)) - 1, 0)))
        push!(X, x)
    end

    isempty(isos) && throw(ArgumentError("no abundance rows parsed from $path"))
    return Abundances(cycle, time, t9, rho, isos, X)
end

Base.length(ab::Abundances) = length(ab.iso)
isotopes(ab::Abundances) = ab.iso

function Base.getindex(ab::Abundances, iso::Isotope)
    idx = findfirst(==(iso), ab.iso)
    idx === nothing ? 0.0 : ab.X[idx]
end
Base.getindex(ab::Abundances, s::AbstractString) = ab[Isotope(s)]

"Mass fraction of `iso` in `ab` (0.0 if absent)."
mass_fraction(ab::Abundances, iso) = ab[iso isa Isotope ? iso : Isotope(iso)]

"""
    DataFrame(ab::Abundances) -> DataFrame

Tidy table with `:Z, :A, :N, :isomer, :isotope, :X` — the form the nuclear-chart
plots consume.
"""
function DataFrames.DataFrame(ab::Abundances)
    DataFrame(
        Z = [i.Z for i in ab.iso],
        A = [i.A for i in ab.iso],
        N = [neutron_number(i) for i in ab.iso],
        isomer = [i.isomer for i in ab.iso],
        isotope = [isotope_name(i) for i in ab.iso],
        X = ab.X,
    )
end

# ---------------------------------------------------------------------------
# Fluxes (flux_NNNNN.DAT)
# ---------------------------------------------------------------------------

"""
    read_fluxes(path) -> DataFrame

Reaction fluxes for one cycle.  Columns: `:index`, the start/end nuclide
coordinates (`:z_start, :a_start, :n_start, :z_end, :a_end, :n_end`), the start
and end `Isotope`s, and `:flux` (dY/dt), `:energy`, `:timescale`.  The flow runs
from the first reactant (k1) to the last product (k7), matching the file layout.
"""
function read_fluxes(path::AbstractString)
    t = read_flux_table(path)
    isempty(t.index) && throw(ArgumentError("no flux rows parsed from $path"))
    return _flux_dataframe(t.index, t.participants[:, 1], t.participants[:, 2],
                           t.participants[:, 7], t.participants[:, 8],
                           t.flux, t.energy, t.timescale)
end

"""
    read_flux_table(path) -> NamedTuple

Lossless parse of one `flux_NNNNN.DAT`: `index::Vector{Int}`, an `nreac × 8`
`participants::Matrix{Int}` holding the Z/A of all four nuclides in file order
(`Z_k1, A_k1, Z_k3, A_k3, Z_k5, A_k5, Z_k7, A_k7`), and the `flux`, `energy`
and `timescale` columns (`NaN` where a value can't be parsed).
[`read_fluxes`](@ref) is the analysis-friendly view of the same data.
"""
function read_flux_table(path::AbstractString)
    index = Int[]; participants = Int[]
    flux = Float64[]; energy = Float64[]; timescale = Float64[]
    for raw in eachline(path)
        line = strip(raw)
        (isempty(line) || startswith(line, "#")) && continue
        p = split(line)
        length(p) < 12 && continue
        vals = tryparse.(Int, p[1:9])
        any(isnothing, vals) && continue
        fx = tryparse_fortran(p[10]); fx === nothing && continue
        push!(index, vals[1])
        append!(participants, vals[2:9])
        push!(flux, fx)
        push!(energy, something(tryparse_fortran(p[11]), NaN))
        push!(timescale, something(tryparse_fortran(p[12]), NaN))
    end
    return (index = index, participants = permutedims(reshape(participants, 8, :)),
            flux = flux, energy = energy, timescale = timescale)
end

function _flux_dataframe(index, z1, a1, z7, a7, flux, energy, timescale)
    z1 = Int.(z1); a1 = Int.(a1); z7 = Int.(z7); a7 = Int.(a7)
    return DataFrame(
        index = Int.(index),
        z_start = z1, a_start = a1, n_start = a1 .- z1,
        z_end = z7, a_end = a7, n_end = a7 .- z7,
        reactant = Isotope.(z1, a1), product = Isotope.(z7, a7),
        flux = Float64.(flux), energy = Float64.(energy), timescale = Float64.(timescale),
    )
end

# ---------------------------------------------------------------------------
# Time series (x-time.dat)
# ---------------------------------------------------------------------------

"""
    XTime

Whole-run time series from `x-time.dat`: parallel `cycle, time, t9, rho` vectors,
the species list `iso`, and a `nrows × nspecies` mass-fraction matrix `X`.  Index
by isotope (`xt[Isotope("c12")]`) for that species' column, or call
[`series`](@ref) to get an `(x, y)` pair against time, T9 or ρ.
"""
struct XTime
    cycle::Vector{Int}
    time::Vector{Float64}
    t9::Vector{Float64}
    rho::Vector{Float64}
    iso::Vector{Isotope}
    X::Matrix{Float64}
    _index::Dict{Isotope,Int}
end

function read_xtime(path::AbstractString)
    header = ""
    for raw in eachline(path)
        s = strip(raw)
        if startswith(s, "#")
            header = s
            break
        end
    end
    isempty(header) && throw(ArgumentError("no header line found in $path"))

    fields = strip.(split(lstrip(header, ['#']), '|'))
    fields = filter(!isempty, fields)
    length(fields) < 7 && throw(ArgumentError("unexpected x-time header in $path"))

    species = Isotope[]
    for f in fields[7:end]
        dash = findfirst('-', f)
        token = dash === nothing ? f : f[nextind(f, dash):end]
        iso = tryparse(Isotope, strip(token))
        iso === nothing || push!(species, iso)
    end

    # parsed by hand rather than readdlm: x-time.dat can hold E-less Fortran
    # exponents ("1.2-100"), which readdlm leaves as strings
    rows = Vector{Float64}[]
    for raw in eachline(path)
        s = strip(raw)
        (isempty(s) || startswith(s, "#")) && continue
        push!(rows, [parse_fortran(t) for t in split(s)])
    end
    isempty(rows) && throw(ArgumentError("no data rows found in $path"))
    ncols = minimum(length, rows)
    nspecies = min(length(species), ncols - 6)
    species = species[1:nspecies]

    data = reduce(vcat, (permutedims(r[1:(6 + nspecies)]) for r in rows))
    idx = Dict(iso => j for (j, iso) in enumerate(species))
    return XTime(
        Int.(round.(data[:, 1])),
        data[:, 2],
        data[:, 3],
        data[:, 4],
        species, data[:, 7:(6 + nspecies)], idx,
    )
end

"""
    Abundances(xt::XTime, cycle) -> Abundances

One cycle's row of `x-time.dat` as an `Abundances`, the same values
`iso_massfNNNNN.DAT` holds for that cycle (both are written `ES12.5`; mass
fractions are floored at `1e-99` here the way ppn floors them in iso_massf).
"""
function Abundances(xt::XTime, cycle::Integer)
    row = findfirst(==(cycle), xt.cycle)
    row === nothing && throw(ArgumentError("cycle $cycle not in x-time.dat"))
    return Abundances(xt.cycle[row], xt.time[row], xt.t9[row], xt.rho[row],
                      copy(xt.iso), max.(xt.X[row, :], 1e-99))
end

Base.length(xt::XTime) = length(xt.cycle)

function Base.getindex(xt::XTime, iso::Isotope)
    j = get(xt._index, iso, nothing)
    j === nothing ? fill(0.0, length(xt.cycle)) : xt.X[:, j]
end
Base.getindex(xt::XTime, s::AbstractString) = xt[Isotope(s)]

"""
    series(xt, iso; x = :time) -> (xvals, yvals)

Mass fraction of `iso` versus `:time` (s), `:t9` (GK) or `:rho` (g cm⁻³).
"""
function series(xt::XTime, iso; x::Symbol = :time)
    isotope = iso isa Isotope ? iso : Isotope(iso)
    xvals = x === :time ? xt.time : x === :t9 ? xt.t9 : x === :rho ? xt.rho :
        throw(ArgumentError("x must be :time, :t9 or :rho (got :$x)"))
    return xvals, xt[isotope]
end

# ---------------------------------------------------------------------------
# Input files (iniab, trajectory)
# ---------------------------------------------------------------------------

"""
    read_iniab(path) -> Abundances

Initial abundances from an `iniab_*.dat` file (`Z SYMBOL A value`, or
`Z PROT value`).  Returned as `Abundances` with sentinel `cycle = -1` and `NaN`
thermodynamics so it drops straight into the abundance charts.
"""
function read_iniab(path::AbstractString)
    isos = Isotope[]
    X = Float64[]
    for raw in eachline(path)
        line = strip(raw)
        (isempty(line) || startswith(line, "#")) && continue
        p = split(line)
        length(p) < 3 && continue
        tryparse(Int, p[1]) === nothing && continue
        up = uppercase(p[2])
        if up == "PROT"
            push!(isos, Isotope(1, 1, 0)); push!(X, parse_fortran(p[3]))
        elseif up == "NEUT"
            push!(isos, Isotope(0, 1, 0)); push!(X, parse_fortran(p[3]))
        elseif length(p) >= 4
            z = parse(Int, p[1]); a = parse(Int, p[3])
            push!(isos, Isotope(z, a, 0)); push!(X, parse_fortran(p[4]))
        end
    end
    isempty(isos) && throw(ArgumentError("no abundances parsed from $path"))
    return Abundances(-1, NaN, NaN, NaN, isos, X)
end

"""
    read_trajectory(path) -> DataFrame

Thermodynamic trajectory (`time_s`, `temperature_T9`, `density_cgs`), applying the
`AGEUNIT`/`TUNIT`/`RHOUNIT` conversions declared in the file header.
"""
function read_trajectory(path::AbstractString)
    time = Float64[]; temp = Float64[]; dens = Float64[]
    ageunit = "SEC"; tunit = "T9K"; rhounit = "CGS"

    for raw in eachline(path)
        line = strip(raw)
        (isempty(line) || startswith(line, "#")) && continue
        if occursin('=', line)
            key, value = strip.(split(line, '=', limit = 2))
            key = uppercase(key); value = uppercase(value)
            key == "AGEUNIT" && (ageunit = value; continue)
            key == "TUNIT" && (tunit = value; continue)
            key == "RHOUNIT" && (rhounit = value; continue)
            continue
        end
        p = split(line)
        length(p) < 3 && continue
        vals = tryparse.(Float64, p[1:3])
        any(isnothing, vals) && continue
        t, T, rho = vals

        if ageunit in ("YRS", "YR", "YEAR", "YEARS")
            t *= 365.25 * 24 * 3600
        elseif !(ageunit in ("SEC", "S"))
            throw(DomainError(ageunit, "unsupported trajectory AGEUNIT"))
        end
        if tunit == "T8K"
            T /= 10
        elseif tunit != "T9K"
            throw(DomainError(tunit, "unsupported trajectory TUNIT (expected T9K or T8K)"))
        end
        if rhounit == "LOG"
            rho = 10.0^rho
        elseif rhounit != "CGS"
            throw(DomainError(rhounit, "unsupported trajectory RHOUNIT (expected CGS or LOG)"))
        end

        push!(time, t); push!(temp, T); push!(dens, rho)
    end
    return DataFrame(time_s = time, temperature_T9 = temp, density_cgs = dens)
end
