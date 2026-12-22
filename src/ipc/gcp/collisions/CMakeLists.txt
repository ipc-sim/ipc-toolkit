set(SOURCES
  gcp_collision.cpp
  gcp_collision.hpp
  gcp_collision.tpp
  gcp_collision_edge_edge.cpp
  gcp_collision_edge_point.cpp
  gcp_collision_face_point.cpp
)

source_group(TREE "${CMAKE_CURRENT_SOURCE_DIR}" PREFIX "Source Files" FILES ${SOURCES})
target_sources(ipc_toolkit PRIVATE ${SOURCES})
