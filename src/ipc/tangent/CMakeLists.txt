set(SOURCES
  closest_point.hpp
  closest_point.tpp
  relative_velocity.hpp
  tangent_basis.hpp
)

target_sources(ipc_toolkit PRIVATE ${SOURCES})

# Definitions shared between host C++ and CUDA device code; under CUDA the
# helper generates a .cu wrapper per file (see ipc_toolkit_shared_device_sources).
ipc_toolkit_target_shared_device_sources(ipc_toolkit
  closest_point.cpp
  closest_point_edge_edge_hessian_a.cpp
  closest_point_edge_edge_hessian_b.cpp
  closest_point_point_triangle_hessian_0.cpp
  closest_point_point_triangle_hessian_1.cpp
  tangent_basis.cpp
)

################################################################################
# Subfolders
################################################################################