module SAIS402Beta
using LinearAlgebra, Statistics, FFTW, SHA, HDF5, MAT, YAML, JSON3
const VERSION_STRING = "v4.0.3"
const BASELINE_COMMIT = "81c1ace80b3260a34298c10d0ddb2ef390ac28c0"
const ROOT = dirname(@__DIR__)
const RULESET_REVISION = strip(read(joinpath(ROOT,"RULESET_REVISION"),String))
include("numerics.jl")
include("io.jl")
include("scattering.jl")
include("geometry.jl")
include("cells.jl")
include("evidence.jl")
include("pipeline.jl")
export identify_case, classify_fields, run_batch, main, VERSION_STRING
end
