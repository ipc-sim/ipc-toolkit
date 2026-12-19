#pragma once

#include <ipc/config.hpp>

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <ipc/collision_mesh.hpp>
#include <ipc/ccd/additive_ccd.hpp>

#include <Eigen/Core>

#include <cstddef>
#include <cstdint>
#include <optional>

namespace ipc::cuda {

class LBVH;

/// @brief How compute_collision_free_stepsize() runs its device pass.
struct AdditiveCCDStepsizeOptions {
    /// @brief The precision the device pass computes in.
    enum class Precision : uint8_t {
        /// @brief The same result as the CPU pipeline, to rounding.
        DOUBLE,
        /// @brief Faster on the device, but the time of impact can differ from
        /// double's, by up to a few percent in the worst cases we measured.
        /// Each query is shifted to its mean in double before the cast, and the
        /// edge-edge pairs that float would treat as parallel and double would
        /// not (detail::edges_misclassified_as_parallel()) are left to the CPU.
        FLOAT
    };

    /// @brief The precision the device pass computes in.
    Precision precision = Precision::DOUBLE;

    /// @brief The most iterations a query runs on the device before the CPU
    /// finishes it: 0 for the default (16 in double, 32 in float), or negative
    /// to run every query to completion on the device.
    ///
    /// A few queries need far more iterations than the rest, and one device
    /// thread runs them far more slowly than a CPU thread, so the whole pass
    /// waits on them. The cap ends them early; the CPU runs them again.
    long iteration_cap = 0;
};

/// @brief What compute_collision_free_stepsize() did, for tests and tuning.
struct AdditiveCCDStepsizeStats {
    /// @brief Whether the device pipeline ran. When it cannot (see
    /// compute_collision_free_stepsize()), the CPU pipeline runs instead.
    bool on_device = false;
    /// @brief The candidates the broad phase found.
    size_t num_candidates = 0;
    /// @brief The queries the device did not settle.
    size_t num_unsettled = 0;
    /// @brief The unsettled queries the CPU ran again: those that could still
    /// beat the earliest time of impact the device found.
    size_t num_cpu_queries = 0;
};

/// @brief Computes a maximal step size that is collision free, with the
/// candidates found and checked on the GPU.
///
/// This is ipc::compute_collision_free_stepsize() with a cuda::LBVH broad phase
/// and an AdditiveCCD narrow phase, except that the candidates never leave the
/// device:
///
/// 1. The LBVH finds the face-vertex and edge-edge candidates on the device.
/// 2. Every candidate runs the additive CCD on the device, with the earliest
///    time of impact found so far as its tmax, so a query that cannot beat it
///    stops early. A query that reaches the iteration cap does not count: it
///    only has a lower bound on its time of impact.
/// 3. The queries the device did not settle, and whose lower bound could still
///    beat the earliest time, are copied back and run again on the CPU, in
///    double, starting from the device's earliest time.
///
/// Only the earliest time of impact and those few candidates come back to the
/// host. The result is the earliest time of impact over all candidates, as
/// Candidates::compute_collision_free_stepsize() computes it, with no safety
/// factor applied.
///
/// The device pipeline handles 3D meshes without codimensional vertices or
/// per-primitive thickness, whose collision filter runs on the device (see
/// LBVH::filters_on_device()). For anything else this runs the CPU pipeline
/// with the same broad phase, so the result is always the CPU pipeline's.
///
/// @note Assumes the trajectory is linear.
/// @param mesh The collision mesh.
/// @param vertices_t0 Vertex positions at the start, as rows. Assumed to be intersection free.
/// @param vertices_t1 Vertex positions at the end, as rows.
/// @param min_distance Deprecated: give the mesh a thickness (CollisionMesh::set_thickness()) instead. If given, every pair keeps this distance.
/// @param broad_phase The broad phase, or null to make a new one for this call, which allocates its device memory each time. Its collision filter is set to the mesh's.
/// @param narrow_phase_ccd The narrow phase: its conservative rescaling and iteration limit apply on both the device and the CPU.
/// @param options How the device pass runs.
/// @param[out] stats What the computation did, or null.
/// @returns A step-size \f$\in [0, 1]\f$ that is collision free. A value of 1.0 if a full step and 0.0 is no step.
double compute_collision_free_stepsize(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    const std::optional<double> min_distance = std::nullopt,
    LBVH* broad_phase = nullptr,
    const AdditiveCCD& narrow_phase_ccd = AdditiveCCD(),
    const AdditiveCCDStepsizeOptions& options = {},
    AdditiveCCDStepsizeStats* stats = nullptr);

} // namespace ipc::cuda

#endif // IPC_TOOLKIT_WITH_CUDA
