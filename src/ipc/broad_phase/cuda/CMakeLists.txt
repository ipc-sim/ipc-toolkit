set(SOURCES
  lbvh_build.cu
  lbvh_detect.cu
  lbvh.hpp
  lbvh_impl.cuh
)

target_sources(ipc_toolkit PRIVATE ${SOURCES})
