# io_flux_h5.jl — reader for flux.h5, the packed form of a run's flux_NNNNN.DAT files.
#
# ppn's single-zone frame can only write per-cycle text files (HDF5 output exists
# only in the multi-zone mppnp frame, via NuGrid's SE library, and even that never
# stores fluxes), so tools/pack_run.jl packs the flux_*.DAT files into one
# compressed flux.h5 after the run finishes. This file only reads it; writing
# lives in tools/ with the rest of the file-munging.
#
# Layout (Julia dimension order; h5py sees the 2-D datasets transposed, i.e.
# (n_reactions, n_cycles)):
#
#   attributes   format = "NuGridJl.flux", format_version = 1
#   cycles       Int32[n_cycles]                cycle number of each row
#   reactions/   index, z_k1, a_k1, z_k3, a_k3, z_k5, a_k5, z_k7, a_k7
#                Int32[n_reactions] each        flux_NNNNN.DAT columns 1-9, verbatim
#   flux         Float64[n_cycles, n_reactions] dY/dt
#   energy       Float64[n_cycles, n_reactions] erg/(g s)
#   timescale    Float64[n_cycles, n_reactions] s
#
# Cycles run fastest so each reaction's history is contiguous: a reaction's
# flux changes smoothly from cycle to cycle, which compresses about twice as
# well as storing each cycle's snapshot together (~4 MB vs ~8 MB for a nova run).

"File name `tools/pack_run.jl` writes into a run's `ppn/` directory."
const FLUX_H5_NAME = "flux.h5"
const FLUX_H5_FORMAT = "NuGridJl.flux"

"The cycle numbers stored in a `flux.h5` file, in file order."
function flux_h5_cycles(path::AbstractString)
    h5open(path, "r") do h
        Int.(read(h["cycles"]))
    end
end

"""
    read_fluxes_h5(path, cycle) -> DataFrame

One cycle's fluxes from a packed `flux.h5`, with exactly the columns and values
[`read_fluxes`](@ref) gives for the `flux_NNNNN.DAT` it was packed from.
"""
function read_fluxes_h5(path::AbstractString, cycle::Integer)
    h5open(path, "r") do h
        cycles = read(h["cycles"])
        j = findfirst(==(cycle), cycles)
        j === nothing && throw(ArgumentError(
            "cycle $cycle not in $path; available: $(Int.(cycles))"))
        r = h["reactions"]
        return _flux_dataframe(read(r["index"]), read(r["z_k1"]), read(r["a_k1"]),
                               read(r["z_k7"]), read(r["a_k7"]),
                               h["flux"][j, :], h["energy"][j, :], h["timescale"][j, :])
    end
end
