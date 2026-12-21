set(SOURCES
  additive_ccd_stepsize.cu
  additive_ccd_stepsize.hpp
)

if(IPC_TOOLKIT_WITH_SCALABLE_CCD)
  list(APPEND SOURCES
    scalable_ccd_stepsize.cpp
    scalable_ccd_stepsize.hpp
  )
endif()

target_sources(ipc_toolkit PRIVATE ${SOURCES})
