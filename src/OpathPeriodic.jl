"""Periodic signed density fitting, restricted HF, thermal traces and response."""
module OpathPeriodic

using LinearAlgebra, Random, Statistics

export PeriodicDFHamiltonian, PeriodicActiveSpace, solve_periodic, periodic_response
export solve_periodic_thermal, run_periodic_lrfep, PeriodicTHCFactor, build_periodic_thc_factor

include("integration/root.jl")
include("model/hamiltonian.jl")
include("integration/gamma.jl")
include("model/thc.jl")
include("hf/fock.jl")
include("hf/mixing.jl")
include("hf/ground.jl")
include("hf/thermal.jl")
include("integration/transitions.jl")
include("integration/active_space.jl")
include("hf/solve.jl")
include("response.jl")
include("sampling/fields.jl")
include("sampling/propagation.jl")
include("sampling/ensembles.jl")
include("sampling/results.jl")
include("sampling/direct.jl")
include("marginal/covariance.jl")
include("marginal/determinants.jl")
include("marginal/paths.jl")
include("marginal/momentum.jl")
include("marginal/krylov.jl")
include("marginal/blocks.jl")
include("marginal/solve.jl")
include("spa/quadrature.jl")
include("spa/solve.jl")
include("sampling/solve.jl")

end
