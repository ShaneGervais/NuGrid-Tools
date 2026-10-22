using Test
using NuGridJl
using DataFrames
using LaTeXStrings
import CairoMakie as CM

const DATA = joinpath(@__DIR__, "data")
const NUPPN = joinpath(DATA, "nuppn_data")

# pack_run.jl is a tool (it deletes files), not package code; included at top
# level so its functions exist before the testsets that call them are compiled
include(joinpath(@__DIR__, "..", "tools", "pack_run.jl"))
include(joinpath(@__DIR__, "..", "tools", "run_parallel.jl"))
include(joinpath(@__DIR__, "..", "tools", "build_decay_sweep.jl"))

@testset "NuGridJl" begin

@testset "elements" begin
    @test proton_number("He") == 2
    @test proton_number("he") == 2
    @test proton_number("Xx") === nothing
    @test element_symbol(6) == "C"
    @test element_symbol(0) == "n"

    @test Isotope("HE  4") == Isotope(2, 4, 0)
    @test Isotope("he4") == Isotope(2, 4, 0)
    @test Isotope("He-4") == Isotope(2, 4, 0)
    @test Isotope("4He") == Isotope(2, 4, 0)
    @test Isotope("26Alg") == Isotope(13, 26, 0)
    @test Isotope("26Alm") == Isotope(13, 26, 1)
    @test Isotope("PROT") == Isotope(1, 1, 0)
    @test Isotope("p") == Isotope(1, 1, 0)
    @test Isotope("NEUT") == Isotope(0, 1, 0)
    @test tryparse(Isotope, "OOOOO") === nothing
    @test_throws ArgumentError Isotope("not-an-isotope!!")

    @test isotope_name(Isotope(0, 1, 0)) == "n"
    @test isotope_name(Isotope(1, 1, 0)) == "p"
    @test isotope_name(Isotope(13, 26, 1)) == "Al-26m"
    @test mass_number(Isotope(13, 26, 0)) == 26
    @test neutron_number(Isotope(13, 26, 0)) == 13
    @test latex_label(Isotope(13, 26, 0)) isa LaTeXString

    @test is_stable(Isotope(6, 12, 0))
    @test !is_stable(Isotope(13, 26, 0))
    @test !is_stable(Isotope(6, 12, 1))  # isomers are never stable
    @test is_magic(20)
    @test !is_magic(21)
end

@testset "io_ppn: abundances" begin
    ab = read_abundances(joinpath(NUPPN, "iso_massf00020.DAT"))
    @test ab.cycle == 20
    @test ab.t9 > 0
    @test ab.rho > 0
    @test length(ab) == length(ab.iso)
    @test ab[Isotope(2, 4, 0)] > 0          # He-4 present
    @test ab["He-4"] == ab[Isotope(2, 4, 0)]
    @test ab[Isotope(999, 999, 0)] == 0.0   # absent species -> 0.0
    @test mass_fraction(ab, "He-4") == ab["He-4"]

    df = DataFrame(ab)
    @test Set(names(df)) == Set(["Z", "A", "N", "isomer", "isotope", "X"])
    @test nrow(df) == length(ab)

    decay = read_abundances(joinpath(NUPPN, "iso_massfdecay.DAT"))
    @test length(decay) > 0
end

@testset "io_ppn: fluxes" begin
    fx = read_fluxes(joinpath(NUPPN, "flux_00020.DAT"))
    @test nrow(fx) > 0
    @test Set(["index", "z_start", "a_start", "n_start", "z_end", "a_end", "n_end",
               "reactant", "product", "flux", "energy", "timescale"]) ⊆ Set(names(fx))
    @test all(fx.flux .>= 0)
end

@testset "io_ppn: Fortran reals" begin
    @test NuGridJl.tryparse_fortran("1.00000E-99") == 1.0e-99
    @test NuGridJl.tryparse_fortran("1.00D-03") == 1.0e-3
    # ES12.5 drops the E once |exponent| > 99
    @test NuGridJl.tryparse_fortran("1.87547-100") == 1.87547e-100
    @test NuGridJl.tryparse_fortran("-9.30942-101") == -9.30942e-101
    @test NuGridJl.tryparse_fortran("7.2+100") == 7.2e100
    @test NuGridJl.tryparse_fortran("OOOOO") === nothing
    @test_throws ArgumentError NuGridJl.parse_fortran("abc")
end

@testset "io_ppn: xtime" begin
    xt = read_xtime(joinpath(NUPPN, "x-time.dat"))
    @test length(xt) == length(xt.cycle)
    @test length(xt) > 1
    xv, yv = series(xt, "He-4"; x = :time)
    @test length(xv) == length(yv) == length(xt)
    @test xv == xt.time
    xv9, _ = series(xt, "He-4"; x = :t9)
    @test xv9 == xt.t9
    @test_throws ArgumentError series(xt, "He-4"; x = :bogus)
    @test all(==(0.0), xt[Isotope(999, 999, 0)])  # absent species -> zeros
end

@testset "io_ppn: iniab and trajectory" begin
    ab = read_iniab(joinpath(DATA, "iniab_test.dat"))
    @test ab.cycle == -1
    @test isnan(ab.time)
    @test ab["p"] ≈ 7.06706E-01
    @test ab["n"] ≈ 1.00143E-99
    @test ab["He-4"] ≈ 2.75150E-01
    @test ab["C-12"] ≈ 3.44311E-03

    traj = read_trajectory(joinpath(DATA, "trajectory_test.dat"))
    @test traj.time_s == [0.0, 1.0, 2.0]
    @test traj.temperature_T9 == [0.20, 0.15, 0.10]
    @test traj.density_cgs == [100.0, 90.0, 80.0]

    traj_units = read_trajectory(joinpath(DATA, "trajectory_test_units.dat"))
    @test traj_units.time_s[2] ≈ 365.25 * 24 * 3600           # 1 YRS -> s
    @test traj_units.temperature_T9 == [2.0, 1.0]              # T8K -> T9K
    @test traj_units.density_cgs == [100.0, 1000.0]            # LOG -> CGS
end

@testset "io_network" begin
    net = read_network(joinpath(NUPPN, "networksetup.txt"))
    @test length(net.isotopes) > 0
    @test length(net.reactions) > 0
    @test any(r -> r.active, net.reactions)

    r = first(net.reactions)
    @test r.rtype isa String
    @test r.source isa String
    @test label(r) isa String
    @test latex_label(r) isa LaTeXString

    physics = read_namelist(joinpath(NUPPN, "ppn_physics.input"))
    @test physics[:NVCP] == 55
    @test physics[:NRCP] == 117
    @test physics[:ININET] == 0
end

@testset "io_isotopedatabase" begin
    db = read_isotopedatabase(joinpath(NUPPN, "isotopedatabase.txt"))
    @test length(db) > 0
    neutron_row = first(db)
    @test neutron_row.iso == Isotope(0, 1, 0)
    @test neutron_row.active
    @test all(e -> e.stable_a >= 0, db)
end

@testset "PPNRun" begin
    run = PPNRun(NUPPN)
    @test !isempty(run.cycles)
    @test first(run.cycles) == 0
    @test last(run.cycles) == 804

    ab_final = abundances(run, :final)
    @test ab_final.cycle == last(run.cycles)
    ab_initial = abundances(run, :initial)
    @test ab_initial.cycle == first(run.cycles)
    @test abundances(run, 20).cycle == 20
    @test_throws ArgumentError abundances(run, 999999)

    decay = abundances(run, :decay)
    @test length(decay) > 0

    fx = fluxes(run, :final)
    @test nrow(fx) > 0

    xt = xtime(run)
    @test length(xt) > 0

    net = network(run)
    @test length(net.reactions) > 0

    db = isotopedatabase(run)
    @test length(db) > 0

    in_ = inputs(run)
    @test in_.physics[:NVCP] == 55

    traj = trajectory(run)
    @test nrow(traj) > 0
    @test traj.time_s[1] == 0.0
end

@testset "PPNSweep" begin
    sweep = PPNSweep(joinpath(DATA, "sweep"))
    @test reactions(sweep) == ["13N_pg_14O"]
    @test factors(sweep, "13N_pg_14O") == [0.5, 2.0]

    lo = sweep_run(sweep, "13N_pg_14O", 0.5)
    hi = sweep_run(sweep, "13N_pg_14O", 2.0)
    @test abundances(lo, :final)["He-4"] == 0.2
    @test abundances(hi, :final)["He-4"] == 0.45
    @test abundances(sweep.baseline, :final)["He-4"] ≈ 0.315401

    @test_throws ArgumentError sweep_run(sweep, "13N_pg_14O", 999.0)
    @test_throws ArgumentError PPNSweep(joinpath(DATA, "no-such-sweep-dir"))
end

@testset "PPNEnsemble" begin
    ens = PPNEnsemble(joinpath(DATA, "ensemble"))
    @test length(ens.samples) == 2
    @test [s.id for s in ens.samples] == [1, 2]

    s1 = sample(ens, 1)
    @test s1.manifest["seed"] == 12345
    @test s1.manifest["rates"][1]["factor"] ≈ 0.82
    @test abundances(s1.run, :final)["He-4"] == 0.28

    s2 = sample(ens, 2)
    @test abundances(s2.run, :final)["He-4"] == 0.36

    @test abundances(ens.baseline, :final)["He-4"] ≈ 0.315401
    @test_throws ArgumentError sample(ens, 999)
    @test_throws ArgumentError PPNEnsemble(joinpath(DATA, "no-such-ensemble-dir"))
end

@testset "npdata" begin
    test_reaction = Reaction(1, true, [Isotope(1, 1, 0), Isotope(6, 12, 0)], [Isotope(7, 13, 0)],
                              "(p,g)", "NACRR", 1.0, 1.0, 1.943, 4)
    npdata_root = joinpath(DATA, "npdata_test")

    @test reaclib_species(Isotope(1, 1, 0)) == "p"
    @test reaclib_species(Isotope(0, 1, 0)) == "n"
    @test reaclib_species(Isotope(6, 12, 0)) == "c12"

    # the decoy file matches the winvn skip-pattern and carries a rate=1 block
    # for the same reaction; if it weren't skipped, this test would see two
    # (label, file) groups instead of one and the wrong rate.
    curves = rate_curve(test_reaction, npdata_root)
    @test Set(curves.file) == Set(["synthetic_reaclib.txt"])
    @test all(curves.rate .≈ exp(10.0))
    @test all(curves.label .== "nacrr")
    @test all(curves.qvalue .== 1.943)

    # explicit `files` bypasses the skip filter
    curves_all = rate_curve(test_reaction, npdata_root; files = ["synthetic_reaclib.txt", "winvn_decoy.dat"])
    @test Set(curves_all.file) == Set(["synthetic_reaclib.txt", "winvn_decoy.dat"])

    no_match = Reaction(2, true, [Isotope(2, 4, 0)], [Isotope(6, 12, 0)], "(a,g)", "X", 1.0, 1.0, 0.0, 3)
    @test_throws ArgumentError rate_curve(no_match, npdata_root)

    fig = rate_plot(test_reaction, npdata_root)
    @test fig isa CM.Figure

    @test reaclib_rate((10.0, 0, 0, 0, 0, 0, 0), 1.0) ≈ exp(10.0)
    @test_throws DomainError reaclib_rate((0.0, 0, 0, 0, 0, 0, 0), -1.0)
end

@testset "starlib_curve" begin
    fixture = joinpath(DATA, "starlib_test", "starlib_fixture.txt")

    curve = starlib_rate_curve(fixture, ["p", "tst1", "tst2"])
    @test nrow(curve) == 60
    @test curve.T9[1] ≈ 0.01
    @test curve.T9[end] ≈ 0.60
    @test curve.rate[1] ≈ 1.0e-10
    @test curve.factor[1] ≈ 1.10
    @test curve.factor[end] ≈ 1.10 + 0.01 * 59

    # order-independent species matching, same as build_sigma_sweep.jl's tool
    @test starlib_rate_curve(fixture, ["tst2", "p", "tst1"]) == curve

    @test_throws ArgumentError starlib_rate_curve(fixture, ["p", "tst1"])       # 0 matches
    @test_throws ArgumentError starlib_rate_curve(fixture, ["p"])               # 0 matches
end

@testset "tables" begin
    df = DataFrame(reaction = ["a", "b"], ratio = [1.23456, missing])
    md = dataframe_to_markdown(df)
    @test occursin("| reaction | ratio |", md)
    @test occursin("1.2346", md)  # rounded to 4 digits

    html = dataframe_to_html(df)
    @test html isa RenderedHTML
    @test occursin("<table>", html.html)
    @test occursin("1.2346", html.html)

    out_path = joinpath(mktempdir(), "table.csv")
    result = save_table(df, out_path)
    @test result === df
    @test isfile(out_path)
end

@testset "sensitivity_iliadis" begin
    sweep = PPNSweep(joinpath(DATA, "sweep"))

    sens = sensitivity(sweep, "13N_pg_14O", "He-4")
    @test sens[0.5] ≈ 0.2 / 0.315401
    @test sens[2.0] ≈ 0.45 / 0.315401

    table = sensitivity_table(sweep, "He-4")
    @test nrow(table) == 2
    @test Set(table.factor) == Set([0.5, 2.0])
    @test all(==("13N_pg_14O"), table.reaction)
    @test all(==("He-4"), table.isotope)

    wide = iliadis_table(sweep, "He-4")
    @test nrow(wide) == 1
    @test Set(names(wide)) == Set(["reaction", "isotope", "0.5", "2.0"])

    ranked = rank_reactions(table, "He-4")
    @test ranked.reaction == ["13N_pg_14O"]
    @test ranked.score[1] ≈ maximum(abs.(log10.([0.2 / 0.315401, 0.45 / 0.315401])))
    @test_throws ArgumentError rank_reactions(table, "He-4"; metric = :bogus)
    @test_throws ArgumentError rank_reactions(table, "C-12")  # not in this table

    fig = sensitivity_plot(sweep, "13N_pg_14O", "He-4")
    @test fig isa CM.Figure
end

@testset "reaction_report" begin
    run = PPNRun(NUPPN)

    flux_list = flux_reaction_list(run; cycle = :final)
    @test nrow(flux_list) > 0
    @test issorted(flux_list.flux; rev = true)
    @test all(flux_list.flux .>= 1e-60)
    @test Set(names(flux_list)) == Set(["index", "reaction", "source", "rtype", "active", "flux", "rate_t9_0"])

    tight_list = flux_reaction_list(run; cycle = :final, threshold = 1.0)  # nothing should pass
    @test nrow(tight_list) == 0

    # whole-trajectory form: peak flux across a set of cycles, not just one.
    # run.cycles[1] == 0 has no flux_00000.DAT (dY/dt isn't meaningful before
    # any integration step) -- that must be skipped, not thrown on, so this
    # deliberately includes it to exercise that.
    @test run.cycles[1] == 0
    @test !isfile(joinpath(NUPPN, "flux_00000.DAT"))
    traj_list = flux_reaction_list(run, run.cycles[1:6])
    @test nrow(traj_list) > 0
    @test issorted(traj_list.flux; rev = true)
    @test Set(names(traj_list)) == Set(["index", "reaction", "source", "rtype", "active", "flux", "peak_cycle", "rate_t9_0"])
    @test all(c -> c in run.cycles[1:6], traj_list.peak_cycle)
    @test all(c -> c != 0, traj_list.peak_cycle)  # cycle 0 was skipped, so it can never be the peak
    # scanning more cycles can only add reactions or raise peak flux, never remove either
    single = flux_reaction_list(run; cycle = run.cycles[2])
    @test Set(single.index) ⊆ Set(traj_list.index)

    # isotope-narrowed form: every row must structurally involve He-4, and
    # narrowing can only ever remove rows relative to the unnarrowed list --
    # also must exactly match reactions_for_isotope's PPNRun method, since
    # that's now a thin wrapper over this same keyword.
    he4 = Isotope(2, 4, 0)
    net = network(run)
    he4_indices = Set(r.index for r in reactions_for_isotope(net, he4))
    he4_flux_list = flux_reaction_list(run; cycle = :final, isotope = he4)
    @test nrow(he4_flux_list) > 0
    @test Set(he4_flux_list.index) ⊆ he4_indices
    @test Set(he4_flux_list.index) ⊆ Set(flux_list.index)
    @test he4_flux_list == reactions_for_isotope(run, he4, :final)

    he4_traj_list = flux_reaction_list(run, run.cycles[1:6]; isotope = he4)
    @test Set(he4_traj_list.index) ⊆ he4_indices
    @test he4_traj_list == reactions_for_isotope(run, he4, run.cycles[1:6])

    sweep = PPNSweep(joinpath(DATA, "sweep"))
    table = sensitivity_table(sweep, "He-4")
    report = sensitivity_reaction_report(table)
    @test nrow(report) == 1
    @test report.reaction[1] == "13N_pg_14O"
    @test report.n_factors[1] == 2
    @test report.n_isotopes[1] == 1
    @test report.worst_isotope[1] == "He-4"
    @test report.sensitive[1] == true  # ratios of ~0.634/~1.427 give |log10| up to ~0.2, above default threshold=0.1

    strict_report = sensitivity_reaction_report(table; threshold = 10.0)
    @test strict_report.sensitive[1] == false
end

@testset "charts smoke test" begin
    run = PPNRun(NUPPN)

    @test abundance_chart(run, :final) isa CM.Figure
    @test abundance_chart(abundances(run, :final)) isa CM.Figure

    @test flux_chart(run, :final) isa CM.Figure
    @test flux_chart(fluxes(run, :final), abundances(run, :final); show_abundance = false) isa CM.Figure

    @test flux_chart(run, :final; show_labels = true, z_range = (5, 10)) isa CM.Figure
    @test_throws ArgumentError flux_chart(fluxes(run, :final), abundances(run, :final); show_labels = true)

    ab1, ab2 = abundances(run, :final), abundances(run, :initial)
    @test ratio_chart(ab1, ab2) isa CM.Figure
    changed = changed_isotopes(ab1, ab2)
    @test nrow(changed) > 0
    @test issorted(abs.(changed.log_ratio); rev = true)

    @test residual_chart(ab1, ab2) isa CM.Figure
    @test residual_chart(ab1, ab2; tolerance = 1.0) isa CM.Figure

    @test abundance_vs_time(run, ["He-4", "C-12"]) isa CM.Figure
    @test abundance_vs_time(run, Isotope(2, 4, 0)) isa CM.Figure

    # a blank tile must only ever mean "not tracked" -- an impossibly strict
    # tolerance/threshold puts every tracked isotope below the color/flux
    # floor, but every one of them must still get a tile+label, so none of
    # these should throw the old "nothing above tolerance" errors anymore.
    @test abundance_chart(run, :final; tolerance = 1.0) isa CM.Figure
    @test flux_chart(run, :final; tolerance = 1.0) isa CM.Figure
    @test ratio_chart(ab1, ab2; tolerance = 1.0) isa CM.Figure

    # hide_below_tolerance = true opts out of that guarantee: isotopes below
    # tolerance are dropped rather than drawn at the color floor.
    @test abundance_chart(run, :final; hide_below_tolerance = true) isa CM.Figure
    @test_throws ArgumentError abundance_chart(run, :final; tolerance = 1.0, hide_below_tolerance = true)

    @test ratio_chart(ab1, ab2; hide_below_tolerance = true) isa CM.Figure
    @test_throws ArgumentError ratio_chart(ab1, ab2; tolerance = 1.0, hide_below_tolerance = true)

    @test residual_chart(ab1, ab2; hide_below_tolerance = true) isa CM.Figure
    @test_throws ArgumentError residual_chart(ab1, ab2; tolerance = 1.0, hide_below_tolerance = true)

    @test flux_chart(run, :final; hide_below_tolerance = true) isa CM.Figure
    @test flux_chart(run, :final; hide_below_tolerance = true, show_abundance = false) isa CM.Figure
    @test_throws ArgumentError flux_chart(run, :final; tolerance = 1.0, hide_below_tolerance = true)

    @test plot_trajectory(run) isa CM.Figure
    @test plot_density_temperature(run) isa CM.Figure
    @test plot_trajectory(trajectory(run)) isa CM.Figure
end

@testset "reaction_lookup" begin
    run = PPNRun(NUPPN)
    net = network(run)

    some_index = first(net.reactions).index
    r = reaction_by_index(net, some_index)
    @test r.index == some_index
    @test r === net.reactions[findfirst(x -> x.index == some_index, net.reactions)]
    @test_throws ArgumentError reaction_by_index(net, -1)

    he4_reactions = reactions_for_isotope(net, Isotope(2, 4, 0))
    @test !isempty(he4_reactions)
    @test all(r -> r.active, he4_reactions)
    @test all(r -> Isotope(2, 4, 0) in r.reactants || Isotope(2, 4, 0) in r.products, he4_reactions)

    all_reactions = reactions_for_isotope(net, Isotope(2, 4, 0); active_only = false)
    @test length(all_reactions) >= length(he4_reactions)

    @test describe_rate(first(he4_reactions)) isa String

    # flux-aware form: structural candidates narrowed to ones that actually
    # carried flux, single-cycle and whole-trajectory
    he4_flux_final = reactions_for_isotope(run, Isotope(2, 4, 0), :final)
    @test nrow(he4_flux_final) > 0
    @test issorted(he4_flux_final.flux; rev = true)
    structural_indices = Set(r.index for r in he4_reactions)
    @test Set(he4_flux_final.index) ⊆ structural_indices

    he4_flux_traj = reactions_for_isotope(run, Isotope(2, 4, 0), run.cycles[1:6])
    @test "peak_cycle" in names(he4_flux_traj)
    @test Set(he4_flux_traj.index) ⊆ structural_indices

    # self-loop diagnostic: every reaction it flags must genuinely share an
    # isotope between reactants and products, and this fixture's full
    # networksetup.txt is known (from the Iliadis2002Compairison Be-7 case)
    # to carry real network_boundaries.F90 redirect artifacts, so it must
    # find at least one.
    loops = self_loop_reactions(net)
    @test !isempty(loops)
    @test all(r -> r.active, loops)
    @test all(r -> !isempty(intersect(r.reactants, r.products)), loops)

    loops_all = self_loop_reactions(net; active_only = false)
    @test length(loops_all) >= length(loops)
end

@testset "pack_run: flux.h5 + x-time fallback" begin
    orig = PPNRun(NUPPN)
    packed = joinpath(mktempdir(), "run")
    cp(NUPPN, packed)
    listing = readdir(packed)

    dry = pack_run!(packed; dry_run = true)
    @test dry.status === :would_pack
    @test readdir(packed) == listing  # a dry run changes nothing

    r = pack_run!(packed)
    @test r.status === :packed
    @test 0 < r.bytes_after < r.bytes_before
    @test isfile(joinpath(packed, FLUX_H5_NAME))
    @test !any(f -> occursin(r"^flux_\d+\.DAT$", f), readdir(packed))
    @test filter(f -> occursin(r"^iso_massf\d+\.DAT$", f), readdir(packed)) ==
          ["iso_massf00000.DAT", "iso_massf00804.DAT"]
    @test isfile(joinpath(packed, "iso_massfdecay.DAT"))
    @test isfile(joinpath(packed, "x-time.dat"))

    # a packed run reads back identically to the original, cycle by cycle
    run = PPNRun(packed)
    @test run.cycles == orig.cycles
    for c in orig.cycles
        a, b = abundances(orig, c), abundances(run, c)
        @test Dict(zip(a.iso, a.X)) == Dict(zip(b.iso, b.X))
        @test has_fluxes(run, c) == has_fluxes(orig, c)
        has_fluxes(orig, c) && @test isequal(fluxes(run, c), fluxes(orig, c))
    end
    @test !has_fluxes(run, 0)
    @test_throws ArgumentError fluxes(run, 0)
    @test abundances(run, :decay).X == abundances(orig, :decay).X
    @test isequal(flux_reaction_list(run, run.cycles), flux_reaction_list(orig, orig.cycles))
    @test flux_chart(run, :final) isa CM.Figure

    @test pack_run!(packed).status === :already_packed
end

@testset "run_parallel: pack knob" begin
    # `true`/`false` stand in for ppn.exe on copies of an already-finished run
    root = mktempdir()
    dirs = [joinpath(root, name) for name in ("packed", "unpacked", "failed")]
    foreach(d -> cp(NUPPN, d), dirs)
    has_flux_dat(d) = any(f -> occursin(r"^flux_\d+\.DAT$", f), readdir(d))

    @test run_parallel(dirs[1:1]; exe = "true", pack = true, verbose = false) == [(dirs[1], true)]
    @test run_parallel(dirs[2:2]; exe = "true", verbose = false) == [(dirs[2], true)]
    @test run_parallel(dirs[3:3]; exe = "false", pack = true, verbose = false) == [(dirs[3], false)]

    @test isfile(joinpath(dirs[1], FLUX_H5_NAME)) && !has_flux_dat(dirs[1])
    @test PPNRun(dirs[1]).cycles == PPNRun(NUPPN).cycles
    for d in dirs[2:3]  # pack off, or the run failed: output left alone
        @test !isfile(joinpath(d, FLUX_H5_NAME)) && has_flux_dat(d)
    end
end

@testset "build_decay_sweep: decay-mode inputs" begin
    dir = mktempdir()
    foreach(f -> cp(joinpath(NUPPN, f), joinpath(dir, f)),
            ("ppn_frame.input", "ppn_physics.input", "ppn_solver.input"))
    patch_decay_inputs!(dir, 86400)
    nl = inputs(PPNRun(dir))
    @test nl.physics[:decay] == true
    @test nl.physics[:decay_time] == 86400.0
    @test nl.frame[:ini_filename] == "post_abundance.DAT"
    # backward Euler would take the whole decay_time as one implicit step
    @test nl.solver[:integration_method] == 1
    # STARLIB's below-grid extrapolation would burn the ejecta (see patch_decay_inputs!)
    @test nl.physics[:starlib_option] == 0
end

@testset "PPNRun: decay-only run found from its parent" begin
    parent = mktempdir()
    mkpath(joinpath(parent, "ppn"))
    cp(joinpath(NUPPN, "iso_massfdecay.DAT"), joinpath(parent, "ppn", "iso_massfdecay.DAT"))
    run = PPNRun(parent)
    @test run.dir == joinpath(parent, "ppn")
    @test isempty(run.cycles)
    @test abundances(run, :decay).X == abundances(PPNRun(NUPPN), :decay).X
end

@testset "pack_run: refuses unfinished or inconsistent runs" begin
    # x-time.dat stops before the last iso_massf: looks like a run still going
    partial = joinpath(mktempdir(), "run")
    cp(NUPPN, partial)
    xt = readlines(joinpath(partial, "x-time.dat"))
    write(joinpath(partial, "x-time.dat"), join(xt[1:end-1], "\n") * "\n")
    @test pack_run!(partial).status === :skipped
    @test isfile(joinpath(partial, "flux_00020.DAT"))

    # an iso_massf that doesn't match x-time.dat: nothing may be deleted
    bad = joinpath(mktempdir(), "run")
    cp(NUPPN, bad)
    iso = joinpath(bad, "iso_massf00400.DAT")
    write(iso, replace(read(iso, String), r"(\s)1\.00000E-99" => s"\g<1>2.00000E-99"; count = 1))
    before = readdir(bad)
    @test pack_run!(bad).status === :failed
    @test readdir(bad) == before
end

end # testset "NuGridJl"
