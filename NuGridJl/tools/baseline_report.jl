# baseline_report.jl — the standard charts and reaction list of one finished nuppn run (a sweep baseline).
#
# Writes into <out_dir>:
#   abundance_initial.png, abundance_final.png
#   flux_<kind>_cycle<N>.png for kind = initial (first cycle with fluxes), hottest (max T9),
#        busiest (most reactions with flux >= --tolerance), final (last cycle)
#   flux_cycles.csv            the four cycles with time, T9, rho, number of reactions above the tolerance
#   reactions_tol<tol>.csv     every reaction with flux >= --tolerance at any cycle (flux_reaction_list),
#                              ranked by peak flux, with its nuclear-physics notation; plus .md (same table)
#
# Usage: julia --project=<NuGridJl> baseline_report.jl <run_dir> <out_dir> [--label TEXT] [--tolerance 1e-10]
#            [--abundance-floor 1e-13] [--element-limit Ca]

if abspath(PROGRAM_FILE) == (@__FILE__) && (isempty(ARGS) || ARGS[1] in ("-h", "--help"))
    println("""Usage: julia baseline_report.jl <run_dir> <out_dir> [--label TEXT] [--tolerance 1e-10]
           [--abundance-floor 1e-13] [--element-limit Ca]
Charts (initial/final abundance; flux at the initial, hottest, busiest and final cycle) and the list of
reactions with flux >= tolerance at any cycle, for one finished ppn run directory.""")
    exit(0)
end

using NuGridJl, DataFrames, CSV, Printf
import CairoMakie as CM

const YEAR_S = 3.15576e7   # ppn's iso_massf "agej" is the age in years

"Reactions with flux >= tolerance in each cycle."
function reactions_per_cycle(run::PPNRun; tolerance = 1e-10)
    cyc = [c for c in run.cycles if has_fluxes(run, c)]
    return cyc, [count(>=(tolerance), fluxes(run, c).flux) for c in cyc]
end

"""
    flux_cycles(run; tolerance = 1e-10) -> DataFrame

The four cycles a baseline report draws: `initial` (first cycle with fluxes), `hottest` (highest T9; first
one if tied), `busiest` (most reactions with flux >= tolerance), `final` (last cycle with fluxes). Only printed
cycles count (`print_cycles` in ppn_frame.input, default every 20th), so `hottest` is the hottest printed cycle.
"""
function flux_cycles(run::PPNRun; tolerance = 1e-10)
    cyc, n = reactions_per_cycle(run; tolerance)
    t9 = [abundances(run, c).t9 for c in cyc]
    pick = ["initial" => 1, "hottest" => argmax(t9), "busiest" => argmax(n), "final" => length(cyc)]
    rows = map(pick) do (kind, k)
        ab = abundances(run, cyc[k])
        (kind = kind, cycle = cyc[k], time_s = ab.time * YEAR_S, T9 = ab.t9, rho = ab.rho, n_reactions = n[k])
    end
    return DataFrame(rows)
end

function baseline_report(run_dir, out_dir; label = "baseline", tolerance = 1e-10, abundance_floor = 1e-13,
                         element_limit = "Ca")
    run = PPNRun(run_dir)
    net = network(run)
    mkpath(out_dir)
    written = String[]
    save(name, fig) = (p = joinpath(out_dir, name); CM.save(p, fig); push!(written, p))

    for which in (:initial, :final)
        save("abundance_$(which).png",
             abundance_chart(run, which; title = "$label — $(which) abundance", element_limit,
                             hide_below_tolerance = true, tolerance = abundance_floor, figure_size = (1400, 950)))
    end

    fc = flux_cycles(run; tolerance)
    CSV.write(joinpath(out_dir, "flux_cycles.csv"), fc); push!(written, joinpath(out_dir, "flux_cycles.csv"))
    for g in groupby(fc, :cycle; sort = false)      # hottest and busiest are often the same cycle: one chart
        r = g[1, :]
        kinds = join(g.kind, " = ")
        ttl = @sprintf("%s — flux, %s cycle %d (t = %.0f s, T9 = %.3f, %d reactions ≥ %.0e)",
                       label, kinds, r.cycle, r.time_s, r.T9, r.n_reactions, tolerance)
        save("flux_$(join(g.kind, "_"))_cycle$(r.cycle).png",
             flux_chart(run, r.cycle; net, tolerance, element_limit, hide_below_tolerance = false,
                        title = ttl, figure_size = (1400, 950)))
    end

    list = flux_reaction_list(run, run.cycles; threshold = tolerance)
    by_index = Dict(r.index => r for r in net.reactions)
    list.notation = [reaction_notation(by_index[i]) for i in list.index]
    select!(list, :index, :notation, :reaction, :source, :rtype, :flux, :peak_cycle, Not([:active, :rate_t9_0]))
    tag = @sprintf("%.0e", tolerance)
    csv = joinpath(out_dir, "reactions_tol$(tag).csv")
    CSV.write(csv, list); push!(written, csv)
    md = joinpath(out_dir, "reactions_tol$(tag).md")
    open(md, "w") do io
        println(io, "# $label: reactions with flux ≥ $tag at any cycle ($(nrow(list)) reactions)\n")
        println(io, "| # | row | reaction | source | peak flux [dY/dt] | peak cycle |")
        println(io, "|---|---|---|---|---|---|")
        for (k, r) in enumerate(eachrow(list))
            @printf(io, "| %d | %d | %s | %s | %.3e | %d |\n", k, r.index, r.notation, r.source, r.flux, r.peak_cycle)
        end
    end
    push!(written, md)
    return (; cycles = fc, reactions = list, written)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    let opts = Dict("--label" => "baseline", "--tolerance" => "1e-10", "--abundance-floor" => "1e-13",
                    "--element-limit" => "Ca"), pos = String[], i = 1
        while i <= length(ARGS)
            if haskey(opts, ARGS[i]); opts[ARGS[i]] = ARGS[i+1]; i += 2
            else push!(pos, ARGS[i]); i += 1 end
        end
        length(pos) == 2 || (println(stderr, "expected <run_dir> <out_dir>"); exit(1))
        res = baseline_report(pos[1], pos[2]; label = opts["--label"], tolerance = parse(Float64, opts["--tolerance"]),
                              abundance_floor = parse(Float64, opts["--abundance-floor"]),
                              element_limit = opts["--element-limit"])
        println(res.cycles)
        println(nrow(res.reactions), " reactions with flux >= ", opts["--tolerance"])
        foreach(println, res.written)
    end
end
