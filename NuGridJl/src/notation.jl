# notation.jl — reactions in nuclear-physics notation, e.g. ¹⁶O(p,γ)¹⁷F, ³He(³He,2p)⁴He, ¹⁷F(β⁺)¹⁷O.
#
# Built from a network row's actual reactants and products (not from its rtype code: VITAL writes
# 3He + 3He -> 4He + 2p as "(v,v)"), so every row gets the right projectile and ejectiles.

const _SUPERSCRIPT = Dict('0' => '⁰', '1' => '¹', '2' => '²', '3' => '³', '4' => '⁴', '5' => '⁵',
                          '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹', 'm' => 'ᵐ', 'g' => 'ᵍ')

_superscript(s::AbstractString) = join(get(_SUPERSCRIPT, c, c) for c in s)

"Light particles written by symbol inside the parentheses (n, p, d, t, α); `nothing` for anything else."
function _particle_symbol(iso::Isotope)
    iso.isomer == 0 || return nothing
    (iso.Z, iso.A) == (0, 1) && return "n"
    (iso.Z, iso.A) == (1, 1) && return "p"
    (iso.Z, iso.A) == (1, 2) && return "d"
    (iso.Z, iso.A) == (1, 3) && return "t"
    (iso.Z, iso.A) == (2, 4) && return "α"
    return nothing
end

# one species as segments: (text, is_superscript)
function _species_segments(iso::Isotope; as_particle::Bool)
    if as_particle
        s = _particle_symbol(iso)
        s === nothing || return [(s, false)]
    end
    segs = [(string(iso.A), true), (element_symbol(iso.Z), false)]
    iso.isomer == 0 || push!(segs, ("m", true))
    return segs
end

# a list of species, grouped with multiplicities: [p, p] -> "2p"; different species joined by "+"
function _group_segments(isos::Vector{Isotope})
    isempty(isos) && return Tuple{String,Bool}[]
    counts = Dict{Isotope,Int}()
    order = Isotope[]
    for i in isos
        haskey(counts, i) || push!(order, i)
        counts[i] = get(counts, i, 0) + 1
    end
    segs = Tuple{String,Bool}[]
    for (k, i) in enumerate(order)
        k > 1 && push!(segs, ("", false))           # separator marker, rendered as " + " below
        counts[i] > 1 && push!(segs, (string(counts[i]), false))
        append!(segs, _species_segments(i; as_particle = true))
    end
    return segs
end

"""
    reaction_segments(r::Reaction) -> Vector{Tuple{String,Bool}}

The pieces of `r` in nuclear notation, target(projectile,ejectiles)residual, as `(text, superscript)` pairs
(the mass numbers are superscripts). Target = heaviest reactant, residual = heaviest product. Capture
reactions get γ as ejectile, photodisintegrations γ as projectile; one-body weak rows `(+,g)`/`(-,g)`
are written ¹⁷F(β⁺)¹⁷O / (β⁻), `(e,…)` electron captures (e⁻,ν).
"""
function reaction_segments(r::Reaction)
    reac, prod = copy(r.reactants), copy(r.products)
    (isempty(reac) || isempty(prod)) && return [(r.rtype, false)]
    # target: the heaviest reactant that is not a light particle (³He(α,γ)⁷Be, not ⁴He(³He,γ)⁷Be)
    heavy = [k for k in eachindex(reac) if _particle_symbol(reac[k]) === nothing]
    pool = isempty(heavy) ? collect(eachindex(reac)) : heavy
    t = pool[argmax(mass_number.(reac[pool]))]; target = reac[t]; deleteat!(reac, t)
    h = argmax(mass_number.(prod)); residual = prod[h]; deleteat!(prod, h)
    code = lowercase(strip(r.rtype, ['(', ')', ' ']))
    # one-body rows that are neither a decay code nor a photodisintegration: ⁸B → 2α, ⁸Be → 2α
    if isempty(reac) && !(startswith(code, "+") || startswith(code, "-") || startswith(code, "e") || startswith(code, "g"))
        return vcat(_species_segments(target; as_particle = false), [(" → ", false)],
                    _group_segments(vcat([residual], prod)))
    end
    inner = Tuple{String,Bool}[]
    if isempty(reac) && startswith(code, "+")
        push!(inner, ("β⁺", false))
    elseif isempty(reac) && startswith(code, "-")
        push!(inner, ("β⁻", false))
    elseif isempty(reac) && startswith(code, "e")
        push!(inner, ("e⁻,ν", false))
    else
        append!(inner, isempty(reac) ? [("γ", false)] : _group_segments(reac))
        push!(inner, (",", false))
        append!(inner, isempty(prod) ? [("γ", false)] : _group_segments(prod))
    end
    return vcat(_species_segments(target; as_particle = false), [("(", false)], inner, [(")", false)],
                _species_segments(residual; as_particle = false))
end

_render_sep(t) = t == "" ? "+" : t

"""
    reaction_notation(r::Reaction) -> String

Unicode nuclear notation: `¹⁶O(p,γ)¹⁷F`, `³He(³He,2p)⁴He`, `¹⁷F(β⁺)¹⁷O`, `²⁵Mg(p,γ)²⁶Alᵐ`.
"""
reaction_notation(r::Reaction) = join(s ? _superscript(t) : _render_sep(t) for (t, s) in reaction_segments(r))

"""
    reaction_rich(r::Reaction) -> Makie rich text

Same as [`reaction_notation`](@ref) for Makie labels/ticks, with real superscripts (`CM.superscript`), so it
renders in the LaTeX theme font. Pass `color` to tint the whole label.
"""
function reaction_rich(r::Reaction; color = nothing)
    parts = Any[s ? CM.superscript(t) : _render_sep(t) for (t, s) in reaction_segments(r)]
    return color === nothing ? CM.rich(parts...) : CM.rich(parts...; color)
end

"""
    isotope_notation(iso) -> String

`¹⁷O`, `²⁶Alᵐ` (accepts an `Isotope` or a name `Isotope` can parse, e.g. `"O-17"`, `"AL26"`).
"""
isotope_notation(iso::Isotope) = string(_superscript(string(iso.A)), element_symbol(iso.Z), iso.isomer == 0 ? "" : "ᵐ")
isotope_notation(name::AbstractString) = isotope_notation(Isotope(name))

"[`isotope_notation`](@ref) as Makie rich text."
isotope_rich(iso::Isotope) = iso.isomer == 0 ? CM.rich(CM.superscript(string(iso.A)), element_symbol(iso.Z)) :
                             CM.rich(CM.superscript(string(iso.A)), element_symbol(iso.Z), CM.superscript("m"))
isotope_rich(name::AbstractString) = isotope_rich(Isotope(name))
