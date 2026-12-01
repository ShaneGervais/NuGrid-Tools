# sensitivity_report.jl — ranking plots and Iliadis (2002)-style tables of a one-reaction-at-a-time ±σ sweep,
# with every reaction grouped by its rate source (STARLIB, NACRE I/II, Iliadis 2001, VITAL, JINA REACLIB, ...).
#
# Reads the layout written by build_sigma_sweep.jl + make_reaction_lists.jl (--sigma-nacre):
#   <case>/sweep_lists/opt<N>_reactions.csv        reaction list (index, source, uncertainty, flat_fu, excluded)
#   <root>/sweep_opt<N>_sigma/<name>/{baseline_opt<N>,run_<σ>sigma_opt<N>}/ppn   STARLIB + NACRE rows (rate_sigma)
#   <root>/sweep_opt<N>_flat/<name>/...                                           other rows (rate_factor = f.u.^σ)
# with <root> = <case> (final abundances) or <case>/decay_24h (--which decay: iso_massfdecay.DAT).
#
# Writes into <out_dir>:
#   bar_ratio.png, bar_residual.png          one bar per reaction: max |log10(X_σ/X_base)| / max |(X_σ−X_base)/X_base|
#   scatter_ratio.png, scatter_residual.png  one point per (reaction, affected isotope), coloured by the isotope's
#                                            baseline mass fraction
#   iliadis_ratio.{csv,ods,md}, iliadis_residual.{csv,ods,md}
#                                            per (reaction, isotope) values at −2σ … +2σ, blocks per rate source,
#                                            reactions by ascending target mass, isotopes by ascending mass
#   factor_uncertainties.{csv,ods,md}        what each swept reaction was multiplied by (method, data file, f.u.
#                                            at the T9 of its peak flux and over the trajectory, applied factors)
#   affected_ratio.csv, affected_residual.csv, ranked_ratio.csv, ranked_residual.csv   long/ranked tables
#
# Usage: julia --project=<NuGridJl> sensitivity_report.jl <case_dir> <out_dir> [--opt 2] [--which final|decay]
#            [--decay-dir decay_24h] [--label TEXT]

if abspath(PROGRAM_FILE) == (@__FILE__) && (isempty(ARGS) || ARGS[1] in ("-h", "--help"))
    println("""Usage: julia sensitivity_report.jl <case_dir> <out_dir> [--opt 2] [--which final|decay]
           [--decay-dir decay_24h] [--label TEXT]
Bar/scatter rankings, Iliadis-style tables (grouped by rate source) and the applied factor-uncertainty table of a
±σ sweep made with build_sigma_sweep.jl from make_reaction_lists.jl --sigma-nacre lists.""")
    exit(0)
end

include(joinpath(@__DIR__, "sweep_common.jl"))
using Printf, DelimitedFiles

# ---------------------------------------------------------------- rate-source categories

const SOURCE_CATEGORY = Dict(
    "STL02" => "STARLIB (ETR25)", "STL01" => "STARLIB (MC10/13)",
    "NACRR" => "NACRE I", "NAC2R" => "NACRE II", "ILI01" => "Iliadis et al. 2001",
    "VITAL" => "VITAL (nuppn)", "JINAC" => "JINA REACLIB", "KADON" => "KADoNiS")
const CATEGORY_ORDER = ["STARLIB (ETR25)", "STARLIB (MC10/13)", "NACRE I", "NACRE II",
                        "Iliadis et al. 2001", "VITAL (nuppn)", "JINA REACLIB", "KADoNiS"]
# Wong (2011) colour-blind-safe palette
const CATEGORY_COLOR = Dict(
    "STARLIB (ETR25)" => CM.RGBf(0.00, 0.45, 0.70), "STARLIB (MC10/13)" => CM.RGBf(0.34, 0.71, 0.91),
    "NACRE I" => CM.RGBf(0.84, 0.37, 0.00), "NACRE II" => CM.RGBf(0.80, 0.47, 0.65),
    "Iliadis et al. 2001" => CM.RGBf(0.00, 0.62, 0.45), "VITAL (nuppn)" => CM.RGBf(0.90, 0.62, 0.00),
    "JINA REACLIB" => CM.RGBf(0.40, 0.40, 0.40), "KADoNiS" => CM.RGBf(0.94, 0.89, 0.26))

source_category(src) = get(SOURCE_CATEGORY, src, src)
category_color(cat) = get(CATEGORY_COLOR, cat, CM.RGBf(0.6, 0.6, 0.6))
_category_rank(cat) = (k = findfirst(==(cat), CATEGORY_ORDER); k === nothing ? length(CATEGORY_ORDER) + 1 : k)

const METHOD = Dict("starlib" => "STARLIB f.u.(T9)^σ", "nacre" => "NACRE (High/Adopted)^σ, σ>0; (Adopted/Low)^|σ|, σ<0",
                    "flat" => "flat f.u.^σ (rate_factor)")
const DATA_FILE = Dict(
    "STL02" => "NPDATA/starlib/ETR25_starlib.dat (merged over MC10/13 with starlib_option = 2), f.u. column",
    "STL01" => "NPDATA/starlib/starlib_mc10_mc13_082022.txt, f.u. column",
    "NACRR" => "NPDATA/factor_uncertainty/nacre1_{high,low}.txt (Angulo et al. 1999 tables)",
    "NAC2R" => "NPDATA/factor_uncertainty/nacre2_{high,low}.txt (Xu et al. 2013 tables)")

# ---------------------------------------------------------------- loading

"`r`'s target as in its nuclear notation: heaviest reactant that is not n, p, d, t or α."
function reaction_target(r::Reaction)
    heavy = [i for i in r.reactants if !((i.Z, i.A) in ((0, 1), (1, 1), (1, 2), (1, 3), (2, 4)))]
    pool = isempty(heavy) ? r.reactants : heavy
    return pool[argmax(mass_number.(pool))]
end

"""
    load_sweep(case_dir, opt; which = :final, decay_dir = "decay_24h")
        -> (variants, reactions::DataFrame, network)

One `Variant` per (kept reaction, σ ∈ −2, −1, 1, 2). `reactions` is the kept part of
`sweep_lists/opt<N>_reactions.csv` plus `category`, `notation`, `target` and the sweep `dir` of each reaction.
"""
function load_sweep(case_dir, opt; which::Symbol = :final, decay_dir = "decay_24h")
    df = CSV.read(joinpath(case_dir, "sweep_lists", "opt$(opt)_reactions.csv"), DataFrame)
    df = filter(r -> ismissing(r.excluded) || isempty(r.excluded), df)
    hasproperty(df, :uncertainty) || error("opt$(opt)_reactions.csv has no `uncertainty` column: ",
                                           "make it with make_reaction_lists.jl --sigma-nacre")
    net = network(PPNRun(joinpath(case_dir, "run_opt$opt", "ppn")))
    by_index = Dict(r.index => r for r in net.reactions)
    root = which === :decay ? joinpath(case_dir, decay_dir) : case_dir
    df.name = String.(df.name); df.source = String.(df.source)
    df.category = source_category.(df.source)
    df.notation = [reaction_notation(by_index[i]) for i in df.index]
    df.target = [reaction_target(by_index[i]) for i in df.index]
    df.dir = [joinpath(root, u == "flat" ? "sweep_opt$(opt)_flat" : "sweep_opt$(opt)_sigma", n)
              for (u, n) in zip(df.uncertainty, df.name)]
    missing_dirs = filter(d -> !isdir(d), df.dir)
    isempty(missing_dirs) || error(length(missing_dirs), " reaction directories missing, e.g. ", first(missing_dirs))
    # each reaction's baseline_opt<N> is a symlink to the sweep's shared _baseline_opt<N>; a build_decay_sweep.jl
    # tree mirrors only the shared one
    basedir(d) = (b = joinpath(d, "baseline_opt$opt"); isdir(b) ? b : joinpath(dirname(d), "_baseline_opt$opt"))
    variants = [Variant(r.name, sigma_label(s), Float64(s), PPNRun(joinpath(r.dir, "run_$(s)sigma_opt$opt", "ppn")),
                        PPNRun(joinpath(basedir(r.dir), "ppn")), r.category, r.source)
                for r in eachrow(df) for s in (-2, -1, 1, 2)]
    return variants, df, net
end

# ---------------------------------------------------------------- plots

const FACTOR_LINES = [(log10(2), "×2"), (log10(3), "×3"), (log10(5), "×5"), (1.0, "×10"), (log10(50), "×50")]

_rich_join(parts) = CM.rich(reduce(vcat, [k == 1 ? Any[p] : Any[", ", p] for (k, p) in enumerate(parts)])...)

function _isotope_list_rich(isos; max_shown = 5)
    shown = isos[1:min(max_shown, length(isos))]
    parts = Any[isotope_rich(string(i)) for i in shown]
    length(isos) > max_shown && push!(parts, "+$(length(isos) - max_shown) more")
    return _rich_join(parts)
end

# rich nuclear notation of a reactions-table row, coloured by its rate-source category
_notation_rich(row) = _rich_from_notation(row.notation; color = category_color(row.category))

"Rebuild Makie rich text from a unicode notation string (superscript digits/ᵐ -> superscript)."
function _rich_from_notation(s::AbstractString; color = nothing)
    sup = Dict('⁰' => '0', '¹' => '1', '²' => '2', '³' => '3', '⁴' => '4', '⁵' => '5', '⁶' => '6', '⁷' => '7',
               '⁸' => '8', '⁹' => '9', 'ᵐ' => 'm')
    parts = Any[]; buf = IOBuffer(); in_sup = false
    flush!() = (t = String(take!(buf)); isempty(t) || push!(parts, in_sup ? CM.superscript(t) : t))
    for c in s
        is_sup = haskey(sup, c) && c != '⁺' && c != '⁻'
        is_sup != in_sup && (flush!(); in_sup = is_sup)
        print(buf, is_sup ? sup[c] : c)
    end
    flush!()
    return color === nothing ? CM.rich(parts...) : CM.rich(parts...; color)
end

function _factor_lines!(ax, resid::Bool; ytext)
    for (x, lab) in FACTOR_LINES
        xv = resid ? 10^x - 1 : x                     # residual of a ×f increase is f − 1
        CM.vlines!(ax, xv; color = (:black, 0.45), linestyle = :dash, linewidth = 1.5)
        CM.text!(ax, xv, ytext; text = lab, align = (:center, :bottom), fontsize = 18, color = (:black, 0.7))
    end
end

function _category_legend!(fig, pos, cats; title = "rate source")
    present = sort(unique(cats); by = _category_rank)
    CM.Legend(fig[pos...], [CM.PolyElement(color = category_color(c)) for c in present], present, title;
              framevisible = false, labelsize = 18, titlesize = 19)
end

"""
    sensitivity_bar(ranked, tbl, reactions; value = :log_ratio, title)

One horizontal bar per reaction with any isotope across the bar, length = max |value| over all its variants
and isotopes (`:log_ratio` → |log10(X_σ/X_base)|, linear axis of log values; `:residual` → |(X_σ−X_base)/X_base|,
linear axis), coloured by rate source, labelled with the affected isotopes (largest first). Dashed lines at
×2, ×3, ×5, ×10, ×50 (log10 = 0.30, 0.48, 0.70, 1, 1.70; residual = 1, 2, 4, 9, 49). No grid.
"""
function sensitivity_bar(ranked, tbl, reactions; value::Symbol = :log_ratio, title = "")
    resid = value === :residual
    col = resid ? :max_abs_residual : :max_abs_log_ratio
    shown = sort(filter(:n_isotopes => >(0), ranked), col; rev = true)
    n = nrow(shown)
    info = Dict(r.name => r for r in eachrow(reactions))
    cats = [info[r].category for r in shown.reaction]
    xs = shown[!, col]
    xmax = n == 0 ? 1.0 : maximum(xs)
    with_nugrid_theme(; fontsize = 20) do
        fig = CM.Figure(size = (1700, max(650, 46 * n + 260)))
        xlabel = resid ? "max |(X_σ − X_base) / X_base|  (any affected isotope, σ = ±1, ±2)" :
                         "max |log₁₀(X_σ / X_base)|  (any affected isotope, σ = ±1, ±2)"
        ax = CM.Axis(fig[1, 1]; xlabel, title, yticks = (1:n, [_notation_rich(info[r]) for r in shown.reaction]),
                     yreversed = true, xgridvisible = false, ygridvisible = false, yticklabelsize = 20,
                     xticklabelsize = 18, titlesize = 22)
        n > 0 && CM.barplot!(ax, 1:n, xs; direction = :x, color = category_color.(cats), gap = 0.25)
        for (i, name) in enumerate(shown.reaction)
            isos = isotopes_for_reaction(tbl, name; value)
            isempty(isos) && continue
            CM.text!(ax, xs[i] + 0.012 * xmax, i; text = _isotope_list_rich(isos), align = (:left, :center), fontsize = 17)
        end
        xhi = max(xmax * 1.55, resid ? 1.5 : 0.4)
        CM.xlims!(ax, 0, xhi); CM.ylims!(ax, n + 0.7, -1.6)
        _factor_lines!(ax, resid; ytext = -0.85)
        _category_legend!(fig, (1, 2), cats)
        fig
    end
end

"""
    sensitivity_scatter(ranked, tbl, reactions; value = :log_ratio, title)

Same reactions and order as [`sensitivity_bar`](@ref); one point per (reaction, affected isotope) at its max |value|
over the four σ runs, coloured by the isotope's baseline mass fraction (log10 X_base) and labelled with its name.
Reaction names are coloured by rate source. Dashed factor lines, no grid.
"""
function sensitivity_scatter(ranked, tbl, reactions; value::Symbol = :log_ratio, title = "")
    resid = value === :residual
    col = resid ? :max_abs_residual : :max_abs_log_ratio
    shown = sort(filter(:n_isotopes => >(0), ranked), col; rev = true)
    n = nrow(shown)
    info = Dict(r.name => r for r in eachrow(reactions))
    row = Dict(name => i for (i, name) in enumerate(shown.reaction))
    pts = combine(groupby(filter(:reaction => in(Set(shown.reaction)), tbl), [:reaction, :isotope]),
                  value => (x -> maximum(abs.(x))) => :x, :X_base => first => :X_base)
    pts.y = [row[r] for r in pts.reaction]
    pts.logX = log10.(pts.X_base)
    xmax = isempty(pts) ? 1.0 : maximum(pts.x)
    cats = [info[r].category for r in shown.reaction]
    with_nugrid_theme(; fontsize = 20) do
        fig = CM.Figure(size = (1800, max(650, 52 * n + 260)))
        xlabel = resid ? "|(X_σ − X_base) / X_base|  (max over σ = ±1, ±2)" : "|log₁₀(X_σ / X_base)|  (max over σ = ±1, ±2)"
        ax = CM.Axis(fig[1, 1]; xlabel, title, yticks = (1:n, [_notation_rich(info[r]) for r in shown.reaction]),
                     yreversed = true, xgridvisible = false, ygridvisible = false, yticklabelsize = 20,
                     xticklabelsize = 18, titlesize = 22)
        CM.hlines!(ax, 1:n; color = (:gray, 0.2), linewidth = 0.8)
        crange = isempty(pts) ? (-10.0, 0.0) : (floor(minimum(pts.logX)), ceil(maximum(pts.logX)))
        crange[1] == crange[2] && (crange = (crange[1] - 1, crange[2]))
        sc = CM.scatter!(ax, pts.x, pts.y; color = pts.logX, colormap = :viridis, colorrange = crange,
                         markersize = 20, strokewidth = 1, strokecolor = :black)
        tol = 0.02 * xmax                  # points of one row closer than this share one label
        for g in groupby(sort(pts, [:y, :x]), :y)
            start = 1
            for k in 1:nrow(g)
                (k < nrow(g) && g.x[k+1] - g.x[k] < tol) && continue
                CM.text!(ax, g.x[start], g.y[start] - 0.22; text = _rich_join([isotope_rich(string(i)) for i in g.isotope[start:k]]),
                         align = (:left, :bottom), fontsize = 16, rotation = pi / 6)
                start = k + 1
            end
        end
        CM.xlims!(ax, 0, max(xmax * 1.18, resid ? 1.5 : 0.4)); CM.ylims!(ax, n + 0.7, -1.6)
        _factor_lines!(ax, resid; ytext = -0.85)
        CM.Colorbar(fig[1, 2], sc; label = "log₁₀ X_base of the affected isotope", labelsize = 20, ticklabelsize = 18)
        _category_legend!(fig, (1, 3), cats; title = "rate source\n(reaction label colour)")
        fig
    end
end

# ---------------------------------------------------------------- Iliadis-style tables

"""
    iliadis_blocks(tbl, reactions; value = :log_ratio) -> Vector{Pair{String,DataFrame}}

One block per rate-source category (STARLIB, NACRE I, NACRE II, Iliadis 2001, VITAL, JINA, ...), each with one row
per (reaction, affected isotope): reactions by ascending target mass (A, then Z), isotopes by ascending mass.
Columns: row, reaction (notation), isotope (notation), X_base, then −2σ, −1σ, +1σ, +2σ: `value` where that run
crossed the bar `tbl` was cut on, else blank (`missing`).
"""
function iliadis_blocks(tbl, reactions; value::Symbol = :log_ratio)
    info = Dict(r.name => r for r in eachrow(reactions))
    cols = ["-2σ", "-1σ", "+1σ", "+2σ"]
    blocks = Pair{String,DataFrame}[]
    present = filter(c -> c in Set(info[n].category for n in unique(tbl.reaction)),
                     sort(unique(reactions.category); by = _category_rank))
    for cat in present
        names_in = sort([n for n in unique(tbl.reaction) if info[n].category == cat];
                        by = n -> (info[n].target.A, info[n].target.Z, info[n].index))
        df = DataFrame(row = Int[], reaction = String[], isotope = String[], X_base = Float64[])
        foreach(c -> df[!, c] = Union{Missing,Float64}[], cols)
        for n in names_in
            sub = filter(:reaction => ==(n), tbl)
            for iso in sort(unique(sub.isotope); by = _isotope_key)
                isub = filter(:isotope => ==(iso), sub)
                vals = Dict{String,Union{Missing,Float64}}(c => missing for c in cols)
                for r in eachrow(isub)
                    vals[replace(r.variant, r"^(\d)" => s"+\1")] = r[value]
                end
                push!(df, merge(Dict{String,Any}("row" => info[n].index, "reaction" => info[n].notation,
                                                 "isotope" => isotope_notation(string(iso)), "X_base" => isub.X_base[1]), vals))
            end
        end
        push!(blocks, cat => df)
    end
    return blocks
end

_fmtcell(x::Missing) = ""
_fmtcell(x::AbstractFloat) = @sprintf("%.3g", x)
_fmtcell(x) = string(x)

"Write blocks as `path.csv` (+ `.ods` if LibreOffice is installed) and `path.md`; reaction shown on its first row only."
function write_blocks(path, blocks; title, heading)
    width = maximum(ncol(df) for (_, df) in blocks; init = 1) + 1
    pad(cells) = join(_csv_cell.(vcat(cells, fill("", width - length(cells)))), ",")
    open(path * ".csv", "w") do io
        println(io, pad([title]))
        for (cat, df) in blocks
            println(io, pad([""])); println(io, pad(["$cat — $(heading(cat))"]))
            println(io, pad(vcat(["source"], names(df))))
            prev = ""
            for r in eachrow(df)
                cells = [_fmtcell(x) for x in collect(r)]
                cells[2] == prev ? (cells[2] = "...") : (prev = cells[2])
                println(io, pad(vcat([cat], cells)))
            end
        end
    end
    open(path * ".md", "w") do io
        println(io, "# ", title, "\n")
        for (cat, df) in blocks
            println(io, "## ", cat, "\n\n", heading(cat), "\n")
            println(io, "| ", join(names(df), " | "), " |"); println(io, "|", repeat("---|", ncol(df)))
            prev = ""
            for r in eachrow(df)
                cells = [_fmtcell(x) for x in collect(r)]
                cells[2] == prev ? (cells[2] = "…"; cells[1] = "") : (prev = cells[2])
                println(io, "| ", join(cells, " | "), " |")
            end
            println(io)
        end
    end
    written = [path * ".csv", path * ".md"]
    soffice = Sys.which("soffice")
    if soffice !== nothing
        cmd = `$soffice --headless --infilter=CSV:44,34,76 --convert-to ods --outdir $(dirname(abspath(path))) $(path * ".csv")`
        success(pipeline(cmd; stdout = devnull, stderr = devnull)) && push!(written, path * ".ods")
    end
    return written
end

# ---------------------------------------------------------------- applied factor uncertainties

"`rate_uncertainty_fu.txt` of a run as row => (T9, f_up, f_down) vectors."
function read_fu_file(path)
    d = Dict{Int,NTuple{3,Vector{Float64}}}()
    isfile(path) || return d
    for l in eachline(path)
        startswith(l, "#") && continue
        t = split(l); length(t) == 5 || continue
        i = parse(Int, t[1])
        haskey(d, i) || (d[i] = (Float64[], Float64[], Float64[]))
        push!(d[i][1], parse(Float64, t[3])); push!(d[i][2], parse(Float64, t[4])); push!(d[i][3], parse(Float64, t[5]))
    end
    return d
end

"ln f linear in log T9 between the tabulated points of `rate_uncertainty_fu.txt` (61 points, 0.005–5 GK)."
function interp_fu(T9s, fs, t9)
    x = log10.(T9s); xt = clamp(log10(t9), x[1], x[end])
    k = clamp(searchsortedlast(x, xt), 1, length(x) - 1)
    w = (xt - x[k]) / (x[k+1] - x[k])
    return exp(log(fs[k]) * (1 - w) + log(fs[k+1]) * w)
end

"x per row from `rate_uncertainty_x.txt`."
function read_x_file(path)
    d = Dict{Int,Float64}()
    isfile(path) || return d
    for l in eachline(path)
        startswith(l, "#") && continue
        t = split(l); isempty(t) && continue
        d[parse(Int, t[1])] = parse(Float64, (length(t) > 4 && t[end-2] == "with") ? t[end-4] : t[end-1])
    end
    return d
end

"(rate_index, rate_factor) pairs written in a run's ppn_physics.input."
function read_rate_factors(path)
    idx = Dict{Int,Int}(); fac = Dict{Int,Float64}()
    for l in eachline(path)
        m = match(r"^\s*rate_index\((\d+)\)\s*=\s*(-?\d+)", l); m === nothing || (idx[parse(Int, m[1])] = parse(Int, m[2]))
        m = match(r"^\s*rate_factor\((\d+)\)\s*=\s*([-+0-9.eEdD]+)", l)
        m === nothing || (fac[parse(Int, m[1])] = parse(Float64, replace(m[2], r"[dD]" => "e")))
    end
    return [(idx[k], fac[k]) for k in sort(collect(keys(idx))) if haskey(fac, k) && idx[k] > 0]
end

"""
    factor_uncertainty_table(reactions, case_dir, opt) -> DataFrame

One row per swept reaction: rate source, method, data file, the T9 of its peak flux in the baseline, f_up / f_down
(1σ factors, ≥ 1) at that T9 and their range over the trajectory's T9, and the multiplier applied at −2σ … +2σ at
that T9. STARLIB/NACRE values come from nuppn's own `rate_uncertainty_fu.txt` (the function that applies them);
flat rows from the `rate_factor` in their `ppn_physics.input`. `x_check` confirms each run applied what its
directory name says (x = σ, or rate_factor = f.u.^σ).
"""
function factor_uncertainty_table(reactions, case_dir, opt)
    base = PPNRun(joinpath(case_dir, "run_opt$opt", "ppn"))
    t9_of = Dict(c => abundances(base, c).t9 for c in base.cycles)
    xt = readdlm(joinpath(case_dir, "run_opt$opt", "ppn", "x-time.dat"); comments = true)
    t9lo, t9hi = extrema(xt[:, 3])
    rows = NamedTuple[]
    for r in eachrow(sort(reactions, [order(:category; by = _category_rank), order(:target; by = i -> (i.A, i.Z)), :index]))
        t9p = get(t9_of, r.peak_cycle, NaN)
        runs = Dict(s => joinpath(r.dir, "run_$(s)sigma_opt$opt", "ppn") for s in (-2, -1, 1, 2))
        if r.uncertainty == "flat"
            fu = Float64(r.flat_fu)
            fup = fdn = fu; up_rng = dn_rng = (fu, fu)
            checks = [begin
                          rf = read_rate_factors(joinpath(runs[s], "ppn_physics.input"))
                          any(p -> p[1] == r.index && isapprox(p[2], fu^s; rtol = 1e-6), rf)
                      end for s in (-2, -1, 1, 2)]
            ref = isapprox(fu, sqrt(10); rtol = 1e-9) ? "default √10 (×10 at 2σ): no evaluated uncertainty in the list" :
                                                        "per-reaction f.u. carried from the earlier list (Iliadis et al. 2002)"
            data = "none (rate_factor in ppn_physics.input)"
        else
            fu_tab = read_fu_file(joinpath(runs[1], "rate_uncertainty_fu.txt"))
            haskey(fu_tab, r.index) || error("row $(r.index) not in $(runs[1])/rate_uncertainty_fu.txt")
            T, U, D = fu_tab[r.index]
            fup, fdn = interp_fu(T, U, t9p), interp_fu(T, D, t9p)
            grid = exp10.(range(log10(t9lo), log10(t9hi); length = 200))
            up_rng = extrema(interp_fu(T, U, t) for t in grid); dn_rng = extrema(interp_fu(T, D, t) for t in grid)
            checks = [get(read_x_file(joinpath(runs[s], "rate_uncertainty_x.txt")), r.index, NaN) == s for s in (-2, -1, 1, 2)]
            ref = r.uncertainty == "starlib" ? "STARLIB (Sallaska et al. 2013; ETR25) Monte Carlo rates: lognormal f.u." :
                                               "NACRE I (Angulo et al. 1999) low/adopted/high"
            data = get(DATA_FILE, r.source, "")
        end
        push!(rows, (category = r.category, source = r.source, row = r.index, reaction = r.notation, name = r.name,
                     method = METHOD[r.uncertainty], uncertainty_reference = ref, data_file = data,
                     peak_flux = r.flux, peak_cycle = r.peak_cycle, T9_peak_flux = t9p,
                     f_up_at_peak = fup, f_down_at_peak = fdn,
                     f_up_min = up_rng[1], f_up_max = up_rng[2], f_down_min = dn_rng[1], f_down_max = dn_rng[2],
                     factor_m2 = fdn^-2, factor_m1 = fdn^-1, factor_p1 = fup, factor_p2 = fup^2,
                     x_check = all(checks) ? "ok" : "MISMATCH $(checks)"))
    end
    df = DataFrame(rows)
    rename!(df, :factor_m2 => "factor(−2σ)", :factor_m1 => "factor(−1σ)", :factor_p1 => "factor(+1σ)", :factor_p2 => "factor(+2σ)")
    return df, (t9lo, t9hi)
end

function write_factor_table(path, df, t9range; title)
    CSV.write(path * ".csv", df)
    open(path * ".md", "w") do io
        println(io, "# ", title, "\n")
        @printf(io, "f_up = multiplier at +1σ, f_down = 1/multiplier at −1σ (both ≥ 1); the run at σ multiplies the rate by f_up^σ (σ > 0) or f_down^σ (σ < 0). Values at the T9 of the reaction's peak flux in the baseline; ranges over the trajectory's T9 = %.3f–%.3f GK. STARLIB/NACRE values are read back from nuppn's rate_uncertainty_fu.txt.\n\n", t9range...)
        hdr = ["source", "row", "reaction", "method", "T9 peak", "f_up", "f_down", "f_up range", "f_down range",
               "×(−2σ)", "×(−1σ)", "×(+1σ)", "×(+2σ)", "check"]
        println(io, "| ", join(hdr, " | "), " |"); println(io, "|", repeat("---|", length(hdr)))
        g(x) = @sprintf("%.3g", x)
        for r in eachrow(df)
            println(io, "| ", join([r.category, r.row, r.reaction, r.method, @sprintf("%.3f", r.T9_peak_flux), g(r.f_up_at_peak),
                                    g(r.f_down_at_peak), "$(g(r.f_up_min))–$(g(r.f_up_max))", "$(g(r.f_down_min))–$(g(r.f_down_max))",
                                    g(r."factor(−2σ)"), g(r."factor(−1σ)"), g(r."factor(+1σ)"), g(r."factor(+2σ)"), r.x_check], " | "), " |")
        end
        println(io, "\n## Uncertainty references and data files\n")
        for g2 in groupby(df, [:category, :uncertainty_reference, :data_file]; sort = false)
            println(io, "- **", g2.category[1], "** (", join(g2.reaction, ", "), "): ", g2.uncertainty_reference[1],
                    "; data: ", g2.data_file[1])
        end
    end
    written = [path * ".csv", path * ".md"]
    soffice = Sys.which("soffice")
    if soffice !== nothing
        cmd = `$soffice --headless --convert-to ods --outdir $(dirname(abspath(path))) $(path * ".csv")`
        success(pipeline(cmd; stdout = devnull, stderr = devnull)) && push!(written, path * ".ods")
    end
    return written
end

# ---------------------------------------------------------------- driver

function sensitivity_report(case_dir, out_dir; opt = 2, which::Symbol = :final, decay_dir = "decay_24h",
                            label = "option $opt")
    variants, reactions, _ = load_sweep(case_dir, opt; which, decay_dir)
    when = which === :decay ? "after $(replace(decay_dir, "decay_" => "")) decay" : "end of the trajectory"
    mkpath(out_dir)
    ratio_tbl, resid_tbl = sweep_tables(variants; which)
    srcs = Dict(r.name => r.source for r in eachrow(reactions))
    ranked_r = rank_reactions(ratio_tbl, reactions.name; sources = srcs)
    ranked_s = rank_reactions(resid_tbl, reactions.name; sources = srcs, value = :residual)
    written = String[]
    for (f, t) in (("affected_ratio.csv", ratio_tbl), ("affected_residual.csv", resid_tbl),
                   ("ranked_ratio.csv", ranked_r), ("ranked_residual.csv", ranked_s))
        CSV.write(joinpath(out_dir, f), t); push!(written, joinpath(out_dir, f))
    end
    for (v, tbl, rk, what) in ((:log_ratio, ratio_tbl, ranked_r, "≥ 10 % (ratio ≥ 1.1 or ≤ 1/1.1)"),
                               (:residual, resid_tbl, ranked_s, "> 10 % (|residual| > 0.1)"))
        stem = v === :residual ? "residual" : "ratio"
        ttl = "$label, $when: reactions changing an isotope with X ≥ 1e-10 by $what"
        for (kind, f) in (("bar", sensitivity_bar), ("scatter", sensitivity_scatter))
            p = joinpath(out_dir, "$(kind)_$(stem).png")
            CM.save(p, f(rk, tbl, reactions; value = v, title = ttl)); push!(written, p)
        end
        quantity = v === :residual ? "(X_σ − X_base)/X_base" : "log₁₀(X_σ/X_base)"
        heading(cat) = "$quantity per affected isotope; blank = that run did not cross the bar. " *
                       (startswith(cat, "STARLIB") ? "rate × f.u.(T9)^σ" :
                        startswith(cat, "NACRE") ? "rate × (High/Adopted)^σ (σ>0), (Adopted/Low)^|σ| (σ<0)" :
                        "no tabulated uncertainty: rate × f.u.^σ, per-reaction f.u. in factor_uncertainties")
        append!(written, write_blocks(joinpath(out_dir, "iliadis_$(stem)"), iliadis_blocks(tbl, reactions; value = v);
                                      title = "$label, $when — $quantity (Iliadis et al. 2002 Table 8 style)", heading))
    end
    fu, t9r = factor_uncertainty_table(reactions, case_dir, opt)
    append!(written, write_factor_table(joinpath(out_dir, "factor_uncertainties"), fu, t9r;
                                        title = "$label — factor uncertainties applied in the sweep"))
    return (; ratio_tbl, resid_tbl, ranked_ratio = ranked_r, ranked_residual = ranked_s, factors = fu, written)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    let opts = Dict("--opt" => "2", "--which" => "final", "--decay-dir" => "decay_24h", "--label" => ""), pos = String[], i = 1
        while i <= length(ARGS)
            if haskey(opts, ARGS[i]); opts[ARGS[i]] = ARGS[i+1]; i += 2
            else push!(pos, ARGS[i]); i += 1 end
        end
        length(pos) == 2 || (println(stderr, "expected <case_dir> <out_dir>"); exit(1))
        opt = parse(Int, opts["--opt"])
        res = sensitivity_report(pos[1], pos[2]; opt, which = Symbol(opts["--which"]), decay_dir = opts["--decay-dir"],
                                 label = isempty(opts["--label"]) ? "option $opt" : opts["--label"])
        println(nrow(filter(:n_isotopes => >(0), res.ranked_ratio)), " reactions cross the ratio bar, ",
                nrow(filter(:n_isotopes => >(0), res.ranked_residual)), " the residual bar")
        foreach(println, res.written)
    end
end
