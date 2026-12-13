using Test, LinearAlgebra, OpathPeriodic
using Opath: ISDFHamiltonian, solve_isdf_thermal_fci, lrfep_saddle_hf, solve_fci_isdf
using OpathPeriodic: _periodic_signed_number_ensemble, _periodic_spa_completion!, _periodic_krylov_exp

profile = get(ENV, "OPATH_PERIODIC_TEST_PROFILE", "full")
profile in ("fast", "full") || error("Expected fast or full test profile")

@testset verbose=true "OpathPeriodic" begin
    include("model.jl")
    include("integration.jl")
    include("thermal.jl")
    include("response.jl")
    if profile == "full"
        include("folding.jl")
        include("marginal.jl")
    end
end
