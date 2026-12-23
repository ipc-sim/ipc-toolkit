set(SOURCES
  # Tests
  test_aabb.cpp
  test_broad_phase.cpp
  test_distance_cull.cpp
  test_lbvh.cpp
  test_spatial_hash.cpp
  test_stq.cpp
  test_voxel_size_heuristic.cpp

  # Benchmarks
  benchmark_broad_phase.cpp

  # Utilities
  brute_force_comparison.cpp
  brute_force_comparison.hpp
  lbvh_validation.hpp
)

if(IPC_TOOLKIT_WITH_CUDA)
  list(APPEND SOURCES
    test_gpu_lbvh.cu
    benchmark_lbvh_stages.cu
  )
endif()

target_sources(ipc_toolkit_tests PRIVATE ${SOURCES})

################################################################################
# Subfolders
################################################################################