set(SOURCES
  additive_ccd_stepsize.cu
  additive_ccd_stepsize.hpp
  scalable_ccd_stepsize.cpp
  scalable_ccd_stepsize.hpp
)

target_sources(ipc_toolkit PRIVATE ${SOURCES})
