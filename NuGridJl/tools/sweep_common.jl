# sweep_common.jl -- shared code for the sweep-analysis notebooks (sweep_opt*_*.ipynb).
# Every notebook `include`s this, so the significance criteria are defined once.

using NuGridJl, DataFrames, CSV
import CairoMakie as CM

const ILIADIS_THRESHOLD = log10(1.1)     # ratio X_var/X_base > 1.1 or < 1/1.1 (10 %)
const RESIDUAL_THRESHOLD = 0.1           # |X_var - X_base| / X_base > 10 %

# ---------------------------------------------------------------- reaction lists

"""Kept (non-excluded) reactions of `sweep_lists/opt<N>_reactions.csv`, as name => (index, source, starlib, fu).
`fu` is the flat sweep's per-reaction factor uncertainty (`flat_fu` column), `missing` if the csv has none."""
function kept_reactions(case_dir, opt)
    df = CSV.read(joinpath(case_dir, "sweep_lists", "opt$(opt)_reactions.csv"), DataFrame)
    df = filter(r -> ismissing(r.excluded) || isempty(r.excluded), df)
    fu(r) = hasproperty(r, :flat_fu) ? r.flat_fu : missing
    return Dict(String(r.name) => (index = r.index, source = String(r.source), starlib = r.starlib, fu = fu(r)) for r in eachrow(df))
end

# ---------------------------------------------------------------- variants

struct Variant
    reaction::String
    label::String        # "-2σ", "+1σ", "×0.01", ...
    value::Float64       # sigma, or the factor itself
    run::PPNRun
    base::PPNRun
    group::String        # "STARLIB" / "flat ×10" / "flat f.u." / "factor"
    source::String       # networksetup.txt rate-source label of the factored reaction ("" if unknown)
end

sigma_label(s) = (s > 0 ? "+" : "") * string(Int(s)) * "σ"

function sigma_variants(root, names, opt, group; sigmas = [-2, -1, 1, 2], sources = Dict{String,String}())
    return [Variant(n, sigma_label(s), Float64(s),
                    PPNRun(joinpath(root, n, "run_$(s)sigma_opt$opt")),
                    PPNRun(joinpath(root, n, "baseline_opt$opt")), group, get(sources, n, ""))
            for n in sort(collect(names)) for s in sigmas]
end

function factor_variants(root, names, baseline; factors = [0.01, 0.1, 0.5, 2.0, 10.0, 100.0], sources = Dict{String,String}())
    return [Variant(n, "×" * string(f), f, PPNRun(joinpath(root, n, "run_f$(f)_opt0")), baseline, "factor", get(sources, n, ""))
            for n in sort(collect(names)) for f in factors]
end

# ---------------------------------------------------------------- tables

"""
    sweep_tables(variants; tolerance = 1e-10, which = :final) -> (ratio_table, residual_table)

Both are long tables, one row per (reaction, variant, isotope), comparing the
abundances `which` selects -- `:final` (last trajectory cycle) or `:decay`
(`iso_massfdecay.DAT`, for variants built on a `build_decay_sweep.jl` tree such
as `decay_24h/`):
  ratio_table    : isotopes with X_var/X_base > 1.1 or < 1/1.1
  residual_table : isotopes with |X_var - X_base|/X_base > 0.1

`tolerance` is passed to `changed_isotopes` -- it drops an isotope if *either* abundance is
below it, no matter how big the ratio. Kept at `changed_isotopes`'s own default (1e-10): a
lower tolerance (e.g. 1e-20, tried earlier) does surface real swings in trace isotopes below
1e-10 (e.g. 19F_pa_16O on F-19 in the opt2 baseline, X_base = 3.34e-11, a real ~1500x swing
at -2sigma) -- but it also pulls in isotopes near float noise (X ~ 1e-19) with no
astrophysical significance, inflating n_isotopes/the ranking. 1e-10 is the conservative
choice until that's filtered separately by an abundance-relevance floor.
"""
function sweep_tables(variants; tolerance::Real = 1e-10, which::Symbol = :final)
    rows = NamedTuple[]
    for v in variants
        ab_b, ab_v = abundances(v.base, which), abundances(v.run, which)
        ch = changed_isotopes(ab_v, ab_b; threshold = ILIADIS_THRESHOLD, tolerance)   # X1 = variant, X2 = baseline
        for r in eachrow(ch)
            (isfinite(r.ratio) && r.X2 > 0) || continue
            push!(rows, (reaction = v.reaction, source = v.source, group = v.group, variant = v.label, value = v.value, isotope = r.isotope,
                         X_base = r.X2, X_var = r.X1, ratio = r.ratio, log_ratio = r.log_ratio,
                         residual = (r.X1 - r.X2) / r.X2))
        end
    end
    tbl = isempty(rows) ? DataFrame(reaction = String[], source = String[], group = String[], variant = String[], value = Float64[],
                                    isotope = String[], X_base = Float64[], X_var = Float64[], ratio = Float64[],
                                    log_ratio = Float64[], residual = Float64[]) : DataFrame(rows)
    ratio_table = tbl
    residual_table = filter(:residual => r -> abs(r) > RESIDUAL_THRESHOLD, tbl)
    return ratio_table, residual_table
end

"Per (reaction, variant): how many isotopes crossed the bar and the biggest swing."
function affected_by_variant(tbl)
    isempty(tbl) && return DataFrame()
    g = combine(groupby(tbl, [:reaction, :source, :group, :variant, :value]),
                nrow => :n_isotopes,
                :log_ratio => (x -> maximum(abs.(x))) => :max_abs_log_ratio,
                :isotope => (x -> join(sort(x), ", ")) => :isotopes)
    return sort(g, [:reaction, :value])
end

"""Ranking: reactions ordered by their single biggest swing over all their variants.
`value = :residual` ranks by max |(X_var − X_base)/X_base| instead (use with the residual table)."""
function rank_reactions(tbl, all_names; sources = Dict{String,String}(), value::Symbol = :log_ratio)
    ranked = isempty(tbl) ? DataFrame(reaction = String[], source = String[], n_isotopes = Int[], max_abs_log_ratio = Float64[],
                                      max_abs_residual = Float64[]) :
        combine(groupby(tbl, [:reaction, :source]), :isotope => (x -> length(unique(x))) => :n_isotopes,
                :log_ratio => (x -> maximum(abs.(x))) => :max_abs_log_ratio,
                :residual => (x -> maximum(abs.(x))) => :max_abs_residual)
    missing_names = setdiff(all_names, ranked.reaction)
    ranked = vcat(ranked, DataFrame(reaction = collect(missing_names), source = [get(sources, n, "") for n in missing_names],
                                    n_isotopes = 0, max_abs_log_ratio = 0.0, max_abs_residual = 0.0))
    ranked.max_pct_change = 100 .* (10.0 .^ ranked.max_abs_log_ratio .- 1)
    return sort(ranked, _rank_column(value); rev = true)
end

_rank_column(value) = value === :residual ? :max_abs_residual : :max_abs_log_ratio

"Reaction x variant grid of max |log10(X_var/X_base)| (0 = nothing crossed 10 %)."
function ranking_grid(tbl, variants)
    labels = unique([(v.value, v.label) for v in variants]) |> x -> [l for (_, l) in sort(x)]
    grid = DataFrame(reaction = sort(unique(v.reaction for v in variants)))
    src = Dict(v.reaction => v.source for v in variants)
    grid.source = [src[n] for n in grid.reaction]
    for l in labels
        grid[!, l] = [begin
                          sub = filter(r -> r.reaction == n && r.variant == l, tbl)
                          isempty(sub) ? 0.0 : maximum(abs.(sub.log_ratio))
                      end for n in grid.reaction]
    end
    return grid
end

"Isotopes crossing the ratio bar for reaction `name` in `tbl`, ranked by their own max |log10 ratio| (descending)."
function isotopes_for_reaction(tbl, name; value::Symbol = :log_ratio)
    sub = filter(:reaction => ==(name), tbl)
    isempty(sub) && return String[]
    g = combine(groupby(sub, :isotope), value => (x -> maximum(abs.(x))) => :max_abs)
    sort!(g, :max_abs; rev = true)
    return g.isotope
end

"Label text for one bar: up to `max_shown` isotopes (ranked by `value`), then \"+N more\"."
function isotope_label(tbl, name; max_shown::Integer = 5, value::Symbol = :log_ratio)
    isos = isotopes_for_reaction(tbl, name; value)
    isempty(isos) && return ""
    shown = isos[1:min(max_shown, length(isos))]
    extra = length(isos) - length(shown)
    return extra > 0 ? string(join(shown, ", "), ", +", extra, " more") : join(shown, ", ")
end

"Category label for a reaction's rate source, for `ranking_barplot`'s coloring."
reaction_category(source) = source == "STL02" ? "STARLIB ETR25 (STL02)" :
                             source == "STL01" ? "STARLIB MC10/13 (STL01)" : "non-STARLIB"

const _CATEGORY_COLOR = Dict("STARLIB MC10/13 (STL01)" => :green, "STARLIB ETR25 (STL02)" => :blue,
                              "non-STARLIB" => :red)
const _CATEGORY_ORDER = ("non-STARLIB", "STARLIB MC10/13 (STL01)", "STARLIB ETR25 (STL02)")

"""
    ranking_barplot(ranked, tbl; title = "sensitivity ranking", max_isotopes_shown = 5,
                     min_abs_log_ratio = 1.0, show_legend = false)

Horizontal bar chart of each reaction's `max_abs_log_ratio` (from [`rank_reactions`](@ref)),
restricted to reactions crossing both the 10% bar (`n_isotopes > 0`) and `min_abs_log_ratio`
(default 1.0, i.e. at least a factor of 10), with the isotopes that crossed the bar (from
`tbl`, e.g. `ratio_tbl` from [`sweep_tables`](@ref)) labeled at the end of each bar,
most-affected isotope first.

Bars are colored by rate-source category -- green for STARLIB MC10/MC13 rates (`STL01`), blue for
ETR25 rates (`STL02`), red for everything else -- so a *combined* notebook (STARLIB and
non-STARLIB reactions on the same chart) reads at a glance. `show_legend` defaults to `false`
and is meant to be turned on only in those combined notebooks: a single-category notebook
(`sweep_opt1_starlib`, `sweep_opt2_nonstarlib`, ...) has every bar the same color, so a legend
there would say nothing.
"""
function ranking_barplot(ranked, tbl; title = "sensitivity ranking", max_isotopes_shown::Integer = 5,
                          min_abs_log_ratio::Real = 1.0, show_legend::Bool = false, value::Symbol = :log_ratio)
    # value = :residual: bars are max |(X_var − X_base)/X_base| on a log axis (pass the residual table and a
    # ranking from rank_reactions(...; value = :residual)); min_abs_log_ratio then thresholds that residual.
    col = _rank_column(value)
    resid = value === :residual
    shown = filter(:n_isotopes => >(0), ranked)
    shown = filter(col => >(min_abs_log_ratio), shown)
    labels = [isotope_label(tbl, n; max_shown = max_isotopes_shown, value) for n in shown.reaction]
    categories = reaction_category.(shown.source)
    colors = [_CATEGORY_COLOR[c] for c in categories]
    xs = shown[!, col]
    xmax = isempty(shown) ? 1.0 : maximum(xs)
    with_nugrid_theme() do
        fig = CM.Figure(size = (1100, max(400, 24 * nrow(shown) + 120)))
        xlabel = resid ? "max |(X_var − X_base) / X_base|  (any isotope, any variant)" :
                         "max |log10(X_var / X_base)|  (any isotope, any variant)"
        ax = CM.Axis(fig[1, 1]; xlabel, ylabel = "reaction", xscale = resid ? log10 : identity,
                     title = title, yticks = (1:nrow(shown), shown.reaction), yreversed = true)

        if resid
            CM.barplot!(ax, 1:nrow(shown), xs; direction = :x, color = colors, fillto = RESIDUAL_THRESHOLD)
        else
            CM.barplot!(ax, 1:nrow(shown), xs; direction = :x, color = colors)
        end
        for (i, lab) in enumerate(labels)
            isempty(lab) && continue
            CM.text!(ax, resid ? xs[i] * 1.15 : xs[i] + 0.02 * xmax, i; text = lab, align = (:left, :center), fontsize = 11)
        end
        resid ? CM.xlims!(ax, RESIDUAL_THRESHOLD, xmax * 20) : CM.xlims!(ax, 0, xmax * 1.9)
        if show_legend
            present = [c for c in _CATEGORY_ORDER if c in categories]
            elems = [CM.PolyElement(color = _CATEGORY_COLOR[c]) for c in present]
            CM.axislegend(ax, elems, present; position = :rb)
        end
        fig
    end
end

"""
    ranking_scatter(ranked, tbl; title = "sensitivity ranking", min_abs_log_ratio = 0, show_legend = false,
                    value = :log_ratio)

Scatter version of [`ranking_barplot`](@ref): same reactions in the same order, but one
point per affected isotope (its max |value| over the reaction's variants) instead of one
bar per reaction, each labeled with the isotope's name. Point color is the isotope's Z
(colorbar); reaction names are colored by rate-source category as the bars are.
`value = :residual` plots max |(X_var − X_base)/X_base| on a log axis.
"""
function ranking_scatter(ranked, tbl; title = "sensitivity ranking", min_abs_log_ratio::Real = 0,
                         show_legend::Bool = false, value::Symbol = :log_ratio)
    col = _rank_column(value)
    resid = value === :residual
    shown = filter(:n_isotopes => >(0), ranked)
    shown = filter(col => >(min_abs_log_ratio), shown)
    pts = combine(groupby(filter(:reaction => in(Set(shown.reaction)), tbl), [:reaction, :isotope]),
                  value => (x -> maximum(abs.(x))) => :x)
    row = Dict(n => i for (i, n) in enumerate(shown.reaction))
    pts.y = [row[n] for n in pts.reaction]
    pts.Z = [Isotope(string(i)).Z for i in pts.isotope]
    categories = reaction_category.(shown.source)
    xmax = isempty(pts) ? 1.0 : maximum(pts.x)
    with_nugrid_theme() do
        fig = CM.Figure(size = (1300, max(400, 30 * nrow(shown) + 140)))
        xlabel = resid ? "|(X_var − X_base) / X_base|  (max over the reaction's variants)" :
                         "|log10(X_var / X_base)|  (max over the reaction's variants)"
        ax = CM.Axis(fig[1, 1]; xlabel, ylabel = "reaction", xscale = resid ? log10 : identity, title,
                     yticks = (1:nrow(shown), [CM.rich(n; color = _CATEGORY_COLOR[c]) for (n, c) in zip(shown.reaction, categories)]),
                     yreversed = true)
        CM.hlines!(ax, 1:nrow(shown); color = (:gray, 0.25), linewidth = 0.5)
        sc = CM.scatter!(ax, pts.x, pts.y; color = pts.Z, colormap = :turbo, colorrange = (1, 20),
                         markersize = 9, strokewidth = 0.5, strokecolor = :black)
        # points of one row closer than `tol` (in axis units) share a single label, "O-17/O-18"
        pos(x) = resid ? log10(x) : x
        tol = resid ? 0.04 : 0.012 * xmax
        for g in groupby(sort(pts, [:y, :x]), :y)
            start = 1
            for k in 1:nrow(g)
                (k < nrow(g) && pos(g.x[k+1]) - pos(g.x[k]) < tol) && continue
                CM.text!(ax, g.x[start], g.y[start] - 0.18; text = join(g.isotope[start:k], "/"),
                         align = (:left, :bottom), fontsize = 8, rotation = pi / 5)
                start = k + 1
            end
        end
        resid ? CM.xlims!(ax, RESIDUAL_THRESHOLD * 0.8, xmax * 4) : CM.xlims!(ax, 0, xmax * 1.12)
        CM.Colorbar(fig[1, 2], sc; label = "Z of affected isotope")
        if show_legend
            present = [c for c in _CATEGORY_ORDER if c in categories]
            elems = [CM.PolyElement(color = _CATEGORY_COLOR[c]) for c in present]
            CM.axislegend(ax, elems, present .* " (reaction name color)"; position = :rb)
        end
        fig
    end
end

# ---------------------------------------------------------------- Iliadis-style table

const _ILIADIS_VALUE_HEADING = Dict(
    :residual  => ("(X_σ − X_base)/X_base", "(X_f − X_base)/X_base"),
    :log_ratio => ("log10(X_σ/X_base)", "log10(X_f/X_base)"))

"`(A, Z, isomer)` of a reaction's target (`\"7Be_ag_11C\"` -> 7Be), for ordering reactions."
_target_key(reaction) = (iso = Isotope(first(split(reaction, '_'))); (iso.A, iso.Z, iso.isomer, reaction))
_isotope_key(name) = (iso = Isotope(string(name)); (iso.A, iso.Z, iso.isomer))

_fmt_factor(x) = (y = round(x; sigdigits = 6); isinteger(y) ? string(Int(y)) : string(y))

"Column label for a variant: the sigma label for STARLIB and per-reaction f.u. sweeps, the actual factor (`×0.01`) for a flat ×F sweep."
function _iliadis_column(group, label, value)
    m = match(r"^flat ×([\d.]+)$", group)
    m === nothing && return label
    return "×" * _fmt_factor(parse(Float64, m.captures[1])^value)
end

"""
    iliadis_table(tbl; value = :residual) -> Vector{Pair{String,DataFrame}}

Iliadis et al. (2002, Table 8)-style tables from a long table out of
[`sweep_tables`](@ref) (`resid_tbl` for `value = :residual`, `ratio_tbl` for
`value = :log_ratio`): one block per uncertainty kind, `"STARLIB" => df` then
`"non-STARLIB" => df`. Each block has one row per (reaction, affected isotope),
reactions ordered by their target's A and each reaction's isotopes by A, and one
column per variant (`-2σ … +2σ` for STARLIB, the factor `×0.01 … ×100` for a flat
sweep). A cell is `value` if that variant crossed the bar `tbl` was cut on, else 0.
`fu` (reaction => factor uncertainty) adds an `f.u.` column to the non-STARLIB block.
"""
function iliadis_table(tbl; value::Symbol = :residual, fu = Dict{String,Float64}())
    blocks = Pair{String,DataFrame}[]
    for (name, in_block) in (("STARLIB", ==("STARLIB")), ("non-STARLIB", !=("STARLIB")))
        sub = filter(:group => in_block, tbl)
        isempty(sub) && continue
        sub.column = _iliadis_column.(sub.group, sub.variant, sub.value)
        columns = unique(sort(select(sub, :value, :column), :value).column)
        df = DataFrame(source = String[], reaction = String[], isotope = String[])
        with_fu = name == "non-STARLIB" && !isempty(fu)
        with_fu && (df[!, "f.u."] = Float64[])
        foreach(c -> df[!, c] = Float64[], columns)
        for reaction in sort(unique(sub.reaction); by = _target_key)
            rsub = filter(:reaction => ==(reaction), sub)
            for iso in sort(unique(rsub.isotope); by = _isotope_key)
                row = Dict{String,Any}(c => 0.0 for c in columns)
                for r in eachrow(filter(:isotope => ==(iso), rsub))
                    row[r.column] = r[value]
                end
                with_fu && (row["f.u."] = round(fu[reaction]; sigdigits = 4))
                push!(df, merge(row, Dict("source" => rsub.source[1], "reaction" => reaction, "isotope" => string(iso))))
            end
        end
        push!(blocks, name => df)
    end
    return blocks
end

_csv_cell(x::AbstractString) = occursin(r"[,\"\n]", x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : x
_csv_cell(x) = string(x)

"""
    write_iliadis_table(path, blocks; title, value = :residual) -> Vector{String}

Write [`iliadis_table`](@ref) blocks in the `ili02-style-table-*.ods` layout: a title
row, then per block a heading row, the column header and its rows (a reaction's name
only on its first row, `...` after). `path` is the file name without extension;
writes `path.csv` and, if LibreOffice (`soffice`) is installed, `path.ods`.
Returns the files written.
"""
function write_iliadis_table(path::AbstractString, blocks; title::AbstractString, value::Symbol = :residual)
    sl_quantity, fl_quantity = _ILIADIS_VALUE_HEADING[value]
    heading = Dict(
        "STARLIB" => "STARLIB $sl_quantity: σ = factor uncertainty (f.u.) [factored_rate = rate · f.u.^σ, σ = -2, -1, 1, 2]",
        "non-STARLIB" => "non-STARLIB $fl_quantity: f = rate factor [factored_rate = rate · f]",
        "non-STARLIB f.u." => "non-STARLIB $(replace(fl_quantity, "X_f" => "X_σ")): σ with a per-reaction f.u. (column f.u.) [factored_rate = rate · f.u.^σ, σ = -2, -1, 1, 2]")
    width = maximum(ncol(df) for (_, df) in blocks; init = 1)
    pad(cells) = join(_csv_cell.(vcat(cells, fill("", width - length(cells)))), ",")
    csv = path * ".csv"
    open(csv, "w") do io
        println(io, pad([title]))
        for (name, df) in blocks
            println(io, pad([""]))
            println(io, pad([heading["f.u." in names(df) ? name * " f.u." : name]]))
            println(io, pad(names(df)))
            previous = ""
            for r in eachrow(df)
                reaction = r.reaction == previous ? "..." : r.reaction
                previous = r.reaction
                println(io, pad(Any[r.source, reaction, r.isotope, collect(r)[4:end]...]))
            end
        end
    end
    written = [csv]
    soffice = Sys.which("soffice")
    if soffice !== nothing
        cmd = `$soffice --headless --infilter=CSV:44,34,76 --convert-to ods --outdir $(dirname(abspath(csv))) $csv`
        success(pipeline(cmd; stdout = devnull, stderr = devnull)) && push!(written, path * ".ods")
    end
    return written
end

# ---------------------------------------------------------------- drill-down

hottest_cycle(run) = run.cycles[argmax([abundances(run, c).t9 for c in run.cycles])]

"""
    inspect_variant(v, reaction_index)

Charts for one factored run against its baseline: final abundances, ratio chart, residual chart,
and the flux charts (baseline, then factored) over the Z range around the reaction.
"""
function inspect_variant(v::Variant, reaction_index::Integer)
    ab_b, ab_v = abundances(v.base, :final), abundances(v.run, :final)
    net = network(v.base)
    r = reaction_by_index(net, reaction_index)
    zs = [i.Z for i in vcat(collect(r.reactants), collect(r.products))]
    zr = (max(0, minimum(zs) - 1), maximum(zs) + 1)
    hc = hottest_cycle(v.base)
    ttl = "$(v.reaction) $(v.label)"
    println(ttl, ": Z range ", zr, ", hottest baseline cycle ", hc)
    display(abundance_chart(ab_b; title = "baseline final abundance", hide_below_tolerance = true, tolerance = 1e-13))
    display(abundance_chart(ab_v; title = "$ttl final abundance", hide_below_tolerance = true, tolerance = 1e-13))
    display(ratio_chart(ab_v, ab_b; title = "$ttl : X_var / X_base", hide_below_tolerance = true, tolerance = 1e-20))
    display(residual_chart(ab_b, ab_v; title = "$ttl : present only in baseline (red) / only in factored (blue)", hide_below_tolerance = true))
    display(flux_chart(v.base, hc; net = net, z_range = zr, tolerance = 1e-10, hide_below_tolerance = true,
                       title = "baseline flux, cycle $hc"))
    display(flux_chart(v.run, hc; net = network(v.run), z_range = zr, tolerance = 1e-10, hide_below_tolerance = true,
                       title = "$ttl flux, cycle $hc"))
    return nothing
end

# ---------------------------------------------------------------- STARLIB factoring check

"""
    verify_starlib_factoring(root, name, species, opt; sigmas = [-2,-1,1,2]) -> DataFrame

Reads the STARLIB data file the sweep actually rewrote (the one real, non-symlink file under
run_<σ>sigma_opt<N>/NPDATA) next to the untouched original, and compares
r_σ(T9) / r_median(T9) with f(T9)^σ at every tabulated T9 -- the equation the sweep is meant to apply.
"""
function verify_starlib_factoring(root, name, species, opt; sigmas = [-2, -1, 1, 2])
    rundir(s) = joinpath(root, name, "run_$(s)sigma_opt$opt")
    npdata = joinpath(rundir(sigmas[1]), "NPDATA")
    rel = nothing
    for (dir, _, files) in walkdir(npdata), f in files
        p = joinpath(dir, f)
        islink(p) || (rel = relpath(p, npdata))
    end
    rel === nothing && error("no rewritten data file under $npdata")
    base = starlib_rate_curve(joinpath(root, name, "baseline_opt$opt", "NPDATA", rel), species)
    out = DataFrame(T9 = base.T9, rate_median = base.rate, f_u = base.factor)
    for s in sigmas
        cur = starlib_rate_curve(joinpath(rundir(s), "NPDATA", rel), species)
        out[!, "r/r_med  (σ=$s)"] = cur.rate ./ base.rate
        out[!, "f^σ  (σ=$s)"] = base.factor .^ s
    end
    println("rewritten file: ", rel)
    return out
end

"max relative error between the applied factor and f^σ over all T9 and σ in a `verify_starlib_factoring` table."
function max_factoring_error(tbl, sigmas = [-2, -1, 1, 2])
    return maximum(maximum(abs.(tbl[!, "r/r_med  (σ=$s)"] ./ tbl[!, "f^σ  (σ=$s)"] .- 1)) for s in sigmas)
end

function plot_factored_curves(tbl, name; sigmas = [-2, -1, 1, 2])
    with_nugrid_theme() do
        fig = CM.Figure(size = (800, 500))
        ax = CM.Axis(fig[1, 1]; xlabel = "T9", ylabel = "rate  [cm³ mol⁻¹ s⁻¹]", yscale = log10, xscale = log10,
                     title = "$name: STARLIB median and factored rate curves")
        CM.lines!(ax, tbl.T9, tbl.rate_median; color = :black, label = "median (0σ)", linewidth = 3)
        for (k, s) in enumerate(sigmas)
            CM.lines!(ax, tbl.T9, tbl.rate_median .* tbl[!, "r/r_med  (σ=$s)"]; label = "$(s)σ", color = NUGRID_PALETTE[k])
        end
        CM.axislegend(ax; position = :lt)
        fig
    end
end

# ---------------------------------------------------------------- era comparison helpers

"`sweep_lists/opt<N>_starlib.txt` as name => species tokens."
function read_starlib_list(case_dir, opt)
    d = Dict{String,Vector{String}}()
    for l in eachline(joinpath(case_dir, "sweep_lists", "opt$(opt)_starlib.txt"))
        (isempty(strip(l)) || startswith(l, "#")) && continue
        n, sp = split(l, ':'; limit = 2)
        d[strip(n)] = String.(strip.(split(sp, ',')))
    end
    return d
end

"""
    starlib_fu_at(root, name, species, opt, T9) -> Float64 or missing

The STARLIB factor uncertainty f.u.(T9) of one swept reaction at temperature `T9` (linear interpolation in
log10 T9 between tabulated points, clamped at the ends), read from the untouched original data file.
"""
function starlib_fu_at(root, name, species, opt, T9)
    npdata = joinpath(root, name, "run_1sigma_opt$opt", "NPDATA")
    rel = nothing
    for (dir, _, files) in walkdir(npdata), f in files
        p = joinpath(dir, f)
        islink(p) || (rel = relpath(p, npdata))
    end
    rel === nothing && return missing
    c = starlib_rate_curve(joinpath(root, name, "baseline_opt$opt", "NPDATA", rel), species)
    x, y, xt = log10.(c.T9), c.factor, log10(T9)
    xt <= x[1] && return y[1]
    xt >= x[end] && return y[end]
    k = searchsortedlast(x, xt)
    w = (xt - x[k]) / (x[k+1] - x[k])
    return y[k] * (1 - w) + y[k+1] * w
end

"Uncertainty level a variant represents: |σ| for σ sweeps; 1 for ×0.1/×10 and 2 for ×0.01/×100 in the pure-factor sweep; 0 for ×0.5/×2."
function level_of(group, value)
    group == "factor" || return abs(Int(value))
    return value in (0.1, 10.0) ? 1 : value in (0.01, 100.0) ? 2 : 0
end
