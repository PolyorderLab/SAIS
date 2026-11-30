module SAIS402Beta
using LinearAlgebra, Statistics, FFTW, SHA, HDF5, MAT, YAML, JSON3
const VERSION_STRING = "v4.0.2-beta"
const BASELINE_COMMIT = "4e8d66fdf57d4dfb7cde578bd1badf17ca6e66b8"
const ROOT = dirname(@__DIR__)
include("numerics.jl")
include("io.jl")
include("scattering.jl")
include("geometry.jl")
include("cells.jl")
include("evidence.jl")
include("pipeline.jl")
export identify_case, classify_fields, run_batch, main, VERSION_STRING
end
