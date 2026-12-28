#pragma once

#include <ipc/utils/eigen_ext.hpp>

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace ipc::rigid {

// Forward declarations
class RigidBodies;
struct Pose;

/// @brief Read a rigid body scene from a glTF file and return a RigidBodies object.
///
/// We only read geometry: each mesh node becomes a body named after its node
/// (or mesh), made unique with RigidBodies::make_unique_names over the mesh
/// nodes in file order. A node's world transform composes its ancestors'
/// transforms (TRS or matrix); its rotation becomes the body's pose and the
/// remaining stretch (scale, plus any shear) is baked into the rest
/// positions. All triangle, line, and point primitives of a mesh are merged
/// into one body (lines become codimensional edges), and nodes scaled to zero
/// are skipped. Every body gets a default density of
/// 1000; set physical properties on the returned bodies.
///
/// The exceptions are @p is_dof_fixed and @p center_of_mass. Fixing exactly
/// two rotational DOFs changes the frame a body's inertia is expressed in, and
/// a prescribed center of mass moves the body's origin; both are baked into
/// the body at construction, so we take them here instead of through setters.
///
/// @param filename The input glTF filename.
/// @param convert_planes If true, any square mesh made of exactly two coplanar triangles will be converted to a plane.
/// @param is_dof_fixed Per-DOF fixed flags ([position | rotation]) keyed by body name. Bodies not listed have all DOFs free.
/// @param center_of_mass Prescribed centers of mass keyed by body name, in the file's world coordinates. Bodies not listed use the center of mass computed from their mesh. See RigidBody.
/// @return A pair containing the RigidBodies object and a vector of initial poses for each body.
std::pair<std::shared_ptr<RigidBodies>, std::vector<Pose>> read_gltf(
    const std::string& filename,
    const bool convert_planes = false,
    const std::unordered_map<std::string, VectorMax6b>& is_dof_fixed = {},
    const std::unordered_map<std::string, VectorMax3d>& center_of_mass = {});

} // namespace ipc::rigid
