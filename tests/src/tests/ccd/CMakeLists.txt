set(SOURCES
  # Tests
  test_ccd.cpp
  test_additive_ccd_float.cpp
  test_gpu_ccd.cpp
  test_ccd_benchmark.cpp
  test_edge_edge_ccd.cpp
  test_nonlinear_ccd.cpp
  test_point_edge_ccd.cpp
  test_point_point_ccd.cpp
  test_point_triangle_ccd.cpp

  # Benchmarks
  benchmark_ccd.cpp

  # Utilities
  collision_generator.cpp
  collision_generator.hpp
)

if(IPC_TOOLKIT_WITH_CUDA)
  list(APPEND SOURCES
    test_gpu_additive_ccd.cu
    test_gpu_stepsize.cpp
    benchmark_gpu_stepsize.cpp
  )
endif()

target_sources(ipc_toolkit_tests PRIVATE ${SOURCES})

################################################################################
# Subfolders
################################################################################