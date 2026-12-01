# tools/

Run-orchestration scripts. These are deliberately **not** part of the
`NuGridJl` package — `NuGridJl` (`src/`) only ever reads already-completed
`nuppn` output; anything that writes `ppn_physics.input` or launches
`ppn.exe` lives here instead.

Run with the `NuGridJl` package's own environment, e.g. from this directory's
parent:

```sh
julia --project=. tools/build_sweep.jl <template_dir> <reaction_plan.json> <out_dir> [options]
```

Every script here takes `-h`/`--help` (works even without `--project` set up
— it's checked before the package loads) and, on bad usage, prints the same
help to stderr instead of a bare stacktrace.

## `build_sweep.jl`

Builds an Iliadis (2002)-style one-reaction-at-a-time rate sweep: a
`baseline/` copy of `template_dir` (run once so its `networksetup.txt` is the
authoritative reaction ordering — rate-set changes can shift indices), then a
`<reaction>/fact_<factor>/` directory per entry in a reaction-plan JSON file,
with that reaction's `rate_index`/`rate_factor` written into
`ppn_physics.input`. Read the result back with `NuGridJl.PPNSweep(out_dir)`.

This ports the reaction-resolution logic (`resolve_reaction_index`,
`matching_rows_for_reaction`, `validate_reverse_index`, `copy_ppn`) from
`NovaSensitivityStudy/single-zone/tools/NovaRunTools.jl` onto NuGridJl's
typed `Network`/`Reaction`/`Isotope`, generalized off that module's
`nova_cases/`-specific paths. Deliberately **not** ported:
`source_priority`/`enforce_activation_policy`/`network_edits.json` — that's
network *curation* (making sure each physical reaction has exactly one
active row before a sweep is ever built), a separate concern from
sweep-building that `resolve_reaction_index` doesn't depend on either.
Worth adding as its own `setup_network.jl`-equivalent tool if it turns out
to be needed here too.

Reaction-plan schema — a JSON array (or `{"reactions": [...]}`) of:

```json
{"name": "13N_pg_14O", "factors": [0.5, 2.0]}
```

optionally with `"index"` (force a specific network row instead of
resolving by name — needed when a reaction has more than one active row and
`--priorities` doesn't disambiguate it) and/or `"reverse_index"` (also
factor the reverse reaction by the same amount, for alpha-transfer
reactions — validated to actually be the reverse, not just assumed).

`name` is `<target><channel><product>`, matching the convention already used
throughout `NovaSensitivityStudy`'s `reaction_plan.json` files and sweep
directory names (e.g. `"3He_ag_7Be"`, `"25Mg_pg_26Alg"` for isomer-tagged
products). Channel codes: `pg`, `pa`, `pn`, `pp`, `ag`, `an`, `ap`, `ng`,
`na`, `np`.

`--priorities SRC,...` is a source-label tie-break list, tried in order,
used only on reactions where more than one row is active. If it doesn't
narrow a reaction to one row, `build_sweep` throws rather than guessing —
use an explicit `"index"` for that reaction instead.

`--preset NAME` picks a reaction-*aware* tie-break ladder instead of (or
ahead of, if `--priorities` is also given) the flat list — the priority
order depends on the reaction's type and target mass, not just a single
fixed source ranking. `"iliadis2002"` is the only preset so far (ported
from `NovaSensitivityStudy/single-zone/tools/NovaRunTools.jl`'s
`source_priority`): NACRE below A=20, ILI01 (Iliadis et al. 2002's own
evaluation) from A=20-40 for charged-particle reactions, with separate
ladders for weak and `(n,g)` reactions. `SOURCE_PRESETS` in
`build_sweep.jl` is a plain `Dict{String,Function}` — add more presets
there as other preferred rate-source configurations get worked out.

Use `--dry-run` to build the directory tree and resolve every reaction name
against the network (throws if any name doesn't match, or matches
ambiguously) without actually launching `ppn.exe` — a cheap way to check a
reaction plan before committing real compute to it.

## `run_parallel.jl`

Shared helper: run a command in N directories concurrently, up to a job
limit, logging each to `<dir>/run.log`. `include`d by every `build_*.jl`
script. With `pack = true` it packs each run with `pack_run!` as soon as that
run finishes; every builder exposes this as `--pack` (CLI) / `pack = true`
(Julia), e.g.

```sh
julia --project=. tools/build_sigma_sweep.jl ppn sweep_opt1_starlib \
    --reactions-file sweep_lists/opt1_starlib.txt --options 1 --jobs 4 --pack
```

## `build_decay_sweep.jl`

Post-process finished trajectory run(s) through nuppn's built-in decay-only
mode (`decay`/`decay_time` in `ppn_physics.input`), once unstable species
(Na-22, Al-26, C-14, Be-7, ...) are allowed to keep decaying after the
trajectory ends. Two orchestration layers over the same per-run building
block (`build_decay_run!`):

**`times` mode** — one source run, many decay times (e.g. to find which
decay time best matches a reference baseline):

```sh
julia build_decay_sweep.jl times <source_dir> <out_dir> --times s1,s2,... [options]
```

`--times` is comma-separated; each entry is a bare number of seconds
(auto-labeled — `3600` becomes `decay_1hr/`) or an explicit `label=seconds`
pair (`custom=12345` becomes `decay_custom/`):

```sh
julia build_decay_sweep.jl times run/baseline analysis \
    --times 60,300,600,3600,1yr=3.156e7 --jobs 8
```

Or from Julia directly, with the same `"label" => seconds` pairs the CLI's
bare numbers get auto-labeled into:

```julia
include("build_decay_sweep.jl")
built = build_decay_sweep(baseline_dir, out_dir, [
    "1yr" => 3.156e7, "100yr" => 3.156e9, "1Myr" => 3.156e13,
])  # (directory, seconds) pairs; each dir's result reads via
    # abundances(PPNRun(dir), :decay)
```

**`tree` mode** — one decay time, many source runs: mirrors an entire
`build_sweep.jl` output (`baseline/` plus every `<reaction>/fact_<factor>/`,
found via `discover_ppn_runs`) into `out_dir`, decaying every run by the same
`decay_time`, preserving the relative directory structure so a sensitivity
comparison can be redone post-decay:

```sh
julia build_decay_sweep.jl tree <source_tree_dir> <out_dir> --decay-time SECONDS [options]
# e.g.
julia build_decay_sweep.jl tree run_sweep decay_run_sweep --decay-time 10800 --jobs 8
```

```julia
decayed_dirs = decay_run_tree(sweep_dir, out_dir, 10800.0)  # 3 hr, every run
```

Both share the same mechanics: reuses each source run's already-compiled
`ppn.exe` as-is (`decay`/`decay_time` are runtime namelist knobs, not
compile-time array-sizing parameters — no recompilation needed, same
reasoning as `build_sweep.jl`'s `fact_0.5`/`fact_2.0` variants sharing one
binary), symlinked rather than copied. Each run is seeded from its source's
highest-numbered `iso_massf#####.DAT`, reformatted into the fixed-width
`post_abundance.DAT` that `abundances.F90`'s `iabuini = 11` path
(`load_urs_frischknecht_xin`) expects — *not* nuppn's own per-cycle output
format (an `iabuini = 5` version reading the raw file directly crashed
instantly and unsymbolized; this is the proven-working pattern from
`NovaSensitivityStudy/single-zone/tools/decay_ppn_sweep.jl`/
`decay_time_scan.jl`). `dry_run = true` builds the directories without
launching `ppn.exe`.

## `pack_run.jl`

Shrinks finished runs on disk (a nova run: ~85 MB → ~19 MB) without losing
anything `NuGridJl` reads, either while a sweep runs (`--pack` on any
`build_*.jl`, see `run_parallel.jl`) or afterwards with this script. ppn's single-zone frame has no HDF5 output (only
the multi-zone `mppnp` frame does, via NuGrid's SE library, and it never
stores fluxes), so this packs a run after it finishes:

- `flux_NNNNN.DAT` → one compressed `flux.h5` (layout documented in
  `src/io_flux_h5.jl`);
- `iso_massfNNNNN.DAT` → only the first and last kept, since `x-time.dat`
  already holds every species at every cycle;
- `x-time.dat`, `iso_massfdecay.DAT` and the inputs are left alone.

Nothing is deleted until `flux.h5` has been read back and matches every flux
file value for value, and every iso_massf being removed matches its
`x-time.dat` row. A run that fails a check is left untouched. Runs that look
unfinished (`x-time.dat` missing, or ending before the last iso_massf) are
skipped, so it's safe to point at a sweep that's still running.

```sh
julia --project=. tools/pack_run.jl ../../sweep_opt2_starlib --dry-run   # report only
julia -t 8 --project=. tools/pack_run.jl ../../sweep_opt2_starlib       # pack, 8 threads
```

`PPNRun` reads a packed run exactly like an unpacked one: `run.cycles` still
lists every printed cycle, `fluxes` reads from `flux.h5` and `abundances`
from `x-time.dat`, so notebooks need no changes. The first/last iso_massf
are kept so `build_decay_sweep.jl` still finds its runs and their final
abundances.

## `build_sigma_sweep.jl`

±Nσ sweeps, one reaction at a time, using nuppn's own rate-uncertainty inputs (2026-11-14; needs a `ppn.exe`
built with `physics/source/rate_uncertainty.F90`). A σ run differs from its baseline only by
`rate_sigma_index(1) = <row>`, `rate_sigma(1) = σ` in `ppn_physics.input`. At every timestep nuppn multiplies that row by:
- `fu(T9)^σ` for STARLIB/ETR25 rows (`STL01`/`STL02`), using the f.u. tabulated in the STARLIB file;
- `(High/Adopted)(T9)^σ` for σ > 0 and `(Adopted/Low)(T9)^|σ|` for σ < 0 for NACRE rows (`NACRR`/`NAC2R`), from
  `NPDATA/factor_uncertainty/`.

Reactions are given by networksetup row (`--index`, `--index-file "name: index"`) or by STARLIB species tokens
(`--reaction`, `--reactions-file "name: species,..."`, the old `sweep_lists/opt<N>_starlib.txt` format).
For rows with no tabulated uncertainty, such as VITAL, JINA, Iliadis 2001 and weak rates, `--rate-index` /
`--rate-index-file` with `--base-factor F` still writes a flat `rate_index`/`rate_factor` = F^σ.

For each option, the tool:
1. builds and runs one baseline `<out>/_baseline_opt<N>`. Each reaction's `baseline_opt<N>` is a symlink to it.
2. resolves species tokens to rows in that baseline's `networksetup.txt`. It refuses any row that is off, or that comes
   from a source with no tabulated uncertainty.
3. runs all σ runs of all reactions in one parallel pool.
4. checks every σ run's `rate_uncertainty_x.txt`: only the requested row (plus an isomer sibling nuppn ties to it) may have
   x = σ.

The layout is unchanged (`<name>/baseline_opt<N>/ppn`, `<name>/run_<σ>sigma_opt<N>/ppn`), so `sweep_common.jl`'s
`sigma_variants` reads old and new sweeps alike. NPDATA is a plain symlink in every run, and no rate files are rewritten.
The STARLIB-specific helpers `verify_starlib_factoring` and `starlib_fu_at` in `sweep_common.jl` look for a rewritten
rate file, so they only work on old sweeps. For new sweeps, nuppn's `rate_uncertainty_x.txt` records what was applied.
The pre-2026-11-14 tools, which rewrote STARLIB files, are kept in `../tools_backup_2026-11-14_pre_rate_sigma/`.

```sh
julia --project=. tools/build_sigma_sweep.jl co_nova/ppn sweep_opt2 --index-file sweep_lists/opt2_index.txt --options 2 -j 8
julia --project=. tools/build_sigma_sweep.jl co_nova/ppn sweep_opt2_starlib --reactions-file sweep_lists/opt2_starlib.txt --options 2
```

## `build_mc_ensemble.jl`

Monte Carlo ensemble with nuppn's sampler (`factor_uncertainty_mc = .true.`, `factor_uncertainty_mc_seed = k`).
Each run draws x ~ N(0,1) once for every row with tabulated uncertainties (STARLIB/ETR25 and NACRE). Isomer branches
share their x. Every run writes its x values to `rate_uncertainty_x.txt`.
Layout: `<out>/baseline_opt<N>/ppn` and `<out>/mc_<seed>_opt<N>/ppn`.

```sh
julia --project=. tools/build_mc_ensemble.jl co_nova/ppn mc_opt2 --samples 1000 --options 2 -j 16 --pack
```

The older STARLIB-only sampler (`starlib_mc_rfac`) is legacy. Its seeding gives nearly the same first x for
neighbouring seeds.
