#pragma once

#include <ipc/config.hpp>

#if defined(IPC_TOOLKIT_WITH_CUDA) && defined(IPC_TOOLKIT_WITH_SCALABLE_CCD)

#include <ipc/ccd/default_narrow_phase_ccd.hpp>
#include <ipc/utils/eigen_ext.hpp>

#include <optional>

namespace ipc {
class CollisionMesh;
class SweepAndTiniestQueue;
} // namespace ipc

namespace ipc::cuda {

/// @brief Computes a maximal step size that is collision free, with Scalable CCD's GPU broad phase and Tight Inclusion narrow phase.
///
/// This is the path ipc::compute_collision_free_stepsize() takes for a
/// SweepAndTiniestQueue broad phase. Scalable CCD handles 3D meshes without
/// codimensional vertices, a collision filter, or per-primitive thickness
/// (unless min_distance is given). For anything else this runs the CPU pipeline
/// with the given broad phase.
///
/// @note Assumes the trajectory is linear.
/// @note The tolerance and iteration limit come from narrow_phase_ccd when it is a TightInclusionCCD, and are TightInclusionCCD's defaults otherwise.
/// @param mesh The collision mesh.
/// @param vertices_t0 Vertex positions at the start (rowwise). Assumed to be intersection free.
/// @param vertices_t1 Vertex positions at the end (rowwise).
/// @param min_distance Deprecated: give the mesh a thickness (CollisionMesh::set_thickness()) instead. If given, every pair keeps this distance.
/// @param broad_phase The broad phase for the CPU pipeline, or null to make a new one for this call. Scalable CCD does not use it.
/// @param narrow_phase_ccd The narrow phase whose parameters the GPU CCD uses.
/// @returns A step-size \f$\in [0, 1]\f$ that is collision free: 1.0 for a full step, and otherwise the earliest time of impact scaled by narrow_phase_ccd's conservative rescaling.
double compute_scalable_ccd_collision_free_stepsize(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    const std::optional<double> min_distance = std::nullopt,
    SweepAndTiniestQueue* broad_phase = nullptr,
    const NarrowPhaseCCD& narrow_phase_ccd = DEFAULT_NARROW_PHASE_CCD);

} // namespace ipc::cuda

#endif
