set(SOURCES
  aabb.cpp
  aabb.hpp
  broad_phase.cpp
  broad_phase.hpp
  brute_force.cpp
  brute_force.hpp
  create_broad_phase.cpp
  create_broad_phase.hpp
  default_broad_phase.hpp
  hash_grid.cpp
  hash_grid.hpp
  lbvh.cpp
  lbvh.hpp
  spatial_hash.cpp
  spatial_hash.hpp
  sweep_and_prune.hpp
  sweep_and_tiniest_queue.hpp
  voxel_size_heuristic.cpp
  voxel_size_heuristic.hpp
)

if(IPC_TOOLKIT_WITH_SCALABLE_CCD)
  list(APPEND SOURCES sweep_and_prune.cpp)
  # sweep_and_tiniest_queue.cu is Scalable CCD's GPU broad phase, so only CUDA
  # builds list it. Listed in a CPU build, it would still be compiled as CUDA
  # wherever a parent project enabled the language.
  if(IPC_TOOLKIT_WITH_CUDA)
    list(APPEND SOURCES sweep_and_tiniest_queue.cu)
  endif()
endif()

target_sources(ipc_toolkit PRIVATE ${SOURCES})

add_subdirectory(details)
if(IPC_TOOLKIT_WITH_CUDA)
  add_subdirectory(cuda)
endif()
