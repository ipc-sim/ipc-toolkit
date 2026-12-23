#include "scalable_ccd_stepsize.hpp"

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <ipc/collision_mesh.hpp>
#include <ipc/broad_phase/sweep_and_tiniest_queue.hpp>
#include <ipc/candidates/candidates.hpp>
#include <ipc/candidates/min_distance.hpp>
#include <ipc/ccd/narrow_phase_ccd.hpp>
#include <ipc/ccd/tight_inclusion_ccd.hpp>

#include <scalable_ccd/cuda/ipc_ccd_strategy.hpp>

#include <cassert>
#include <memory>

namespace ipc::cuda {

namespace {
    double cpu_stepsize(
        const CollisionMesh& mesh,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        const std::optional<double> min_distance,
        SweepAndTiniestQueue& broad_phase,
        const NarrowPhaseCCD& narrow_phase_ccd)
    {
        Candidates candidates;
        candidates.build(
            mesh, vertices_t0, vertices_t1,
            /*inflation_radius=*/0.5 * min_distance.value_or(0.0),
            &broad_phase);
        return candidates.compute_collision_free_stepsize(
            mesh, vertices_t0, vertices_t1, min_distance, narrow_phase_ccd);
    }
} // namespace

double compute_scalable_ccd_collision_free_stepsize(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    const std::optional<double> min_distance,
    SweepAndTiniestQueue* broad_phase,
    const NarrowPhaseCCD& narrow_phase_ccd)
{
    assert(vertices_t0.rows() == mesh.num_vertices());
    assert(vertices_t1.rows() == mesh.num_vertices());

    std::unique_ptr<SweepAndTiniestQueue> default_broad_phase;
    if (broad_phase == nullptr) {
        default_broad_phase = std::make_unique<SweepAndTiniestQueue>();
        broad_phase = default_broad_phase.get();
    }

    // Scalable CCD only sees the edges and faces of a 3D mesh, with one
    // minimum distance for every pair and no collision filter.
    const bool supported = vertices_t0.cols() == 3
        && (min_distance.has_value() || !mesh.has_thickness())
        && mesh.num_codim_vertices() == 0 && mesh.can_collide.accepts_all();
    if (!supported) {
        return cpu_stepsize(
            mesh, vertices_t0, vertices_t1, min_distance, *broad_phase,
            narrow_phase_ccd);
    }

    if (min_distance.has_value()) {
        warn_min_distance_deprecated();
    }

    // Extract tolerance and max_iterations from narrow_phase_ccd if it's
    // TightInclusionCCD
    double tolerance = TightInclusionCCD::DEFAULT_TOLERANCE;
    long max_iterations = TightInclusionCCD::DEFAULT_MAX_ITERATIONS;
    if (const TightInclusionCCD* ti_ccd =
            dynamic_cast<const TightInclusionCCD*>(&narrow_phase_ccd)) {
        tolerance = ti_ccd->tolerance;
        max_iterations = ti_ccd->max_iterations;
    }

    const double step_size = scalable_ccd::cuda::ipc_ccd_strategy(
        vertices_t0, vertices_t1, mesh.edges(), mesh.faces(),
        min_distance.value_or(0.0), max_iterations, tolerance);

    return step_size >= 1.0
        ? 1.0
        : (narrow_phase_ccd.conservative_rescaling * step_size);
}

} // namespace ipc::cuda

#endif
