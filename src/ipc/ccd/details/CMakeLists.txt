# The fixed-size additive CCD queries run on the host and the device; see
# src/ipc/distance/CMakeLists.txt for why they are shared device sources.
ipc_toolkit_target_shared_device_sources(ipc_toolkit
  additive_ccd.cpp
)
