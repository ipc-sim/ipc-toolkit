# PolySolve (https://github.com/polyfem/polysolve)
# License: MIT
if(TARGET polysolve::polysolve)
    return()
endif()

message(STATUS "Third-party: creating target 'polysolve::polysolve'")

# Pre-register shared dependencies so this project's pins win over polysolve's
# older ones (both recipe sets guard on the existing targets): finite-diff
# 1.0.4 vs 1.0.2 (the tests need fd::finite_jacobian_tensor), nlohmann/json
# 3.12 vs 3.11, and spdlog 1.17.0 vs 1.9.2.
include(finite_diff)
include(json)
include(spdlog)

include(CPM)
CPMAddPackage(
  URI "gh:polyfem/polysolve#52fefc6ce8d282bf3c7e60987c4820b7d1e0eff8"
  OPTIONS
    # Only the Eigen built-in linear solvers are needed for the demo simulator;
    # disable the optional heavyweight backends and their dependency tails.
    # (Accelerate also conflicts with Eigen's BLAS prototypes on recent macOS SDKs.)
    "POLYSOLVE_WITH_ACCELERATE OFF"
    "POLYSOLVE_WITH_AMGCL OFF"
    "POLYSOLVE_WITH_CHOLMOD OFF"
    "POLYSOLVE_WITH_HYPRE OFF"
    "POLYSOLVE_WITH_MIXED_INTEGER OFF"
    "POLYSOLVE_WITH_MKL OFF"
    "POLYSOLVE_WITH_MPI OFF"
    "POLYSOLVE_WITH_PARDISO OFF"
    "POLYSOLVE_WITH_SPECTRA OFF"
    "POLYSOLVE_WITH_SPQR OFF"
    "POLYSOLVE_WITH_SUPERLU OFF"
    "POLYSOLVE_WITH_TESTS OFF"
    "POLYSOLVE_WITH_UMFPACK OFF"
)

# Folder name for IDE
set_target_properties(polysolve PROPERTIES FOLDER "ThirdParty")
set_target_properties(polysolve_linear PROPERTIES FOLDER "ThirdParty")
