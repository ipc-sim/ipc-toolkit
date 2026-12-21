#include "ipc.hpp"

#include <ipc/config.hpp>
#include <ipc/broad_phase/default_broad_phase.hpp>
#include <ipc/candidates/candidate_vector.hpp>
#include <ipc/candidates/candidates.hpp>
#include <ipc/candidates/min_distance.hpp>
#include <ipc/ccd/tight_inclusion_ccd.hpp>
#include <ipc/geometry/intersection.hpp>
#include <ipc/utils/logger.hpp>
#include <ipc/utils/world_bbox_diagonal_length.hpp>

#if defined(IPC_TOOLKIT_WITH_CUDA) && defined(IPC_TOOLKIT_WITH_SCALABLE_CCD)
#include <scalable_ccd/cuda/ipc_ccd_strategy.hpp>
#endif

#include <ipc/utils/profiler.hpp>

#include <igl/predicates/segment_segment_intersect.h>

namespace ipc {

bool is_step_collision_free(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    const std::optional<double> min_distance,
    BroadPhase* broad_phase,
    const NarrowPhaseCCD& narrow_phase_ccd)
{
    assert(vertices_t0.rows() == mesh.num_vertices());
    assert(vertices_t1.rows() == mesh.num_vertices());
    IPC_TOOLKIT_PROFILE_BLOCK("is_step_collision_free");

    // Broad phase
    Candidates candidates;
    candidates.build(
        mesh, vertices_t0, vertices_t1,
        /*inflation_radius=*/0.5 * min_distance.value_or(0.0), broad_phase);

    // Narrow phase
    return candidates.is_step_collision_free(
        mesh, vertices_t0, vertices_t1, min_distance, narrow_phase_ccd);
}

// ============================================================================

double compute_collision_free_stepsize(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    const std::optional<double> min_distance,
    BroadPhase* broad_phase,
    const NarrowPhaseCCD& narrow_phase_ccd)
{
    assert(vertices_t0.rows() == mesh.num_vertices());
    assert(vertices_t1.rows() == mesh.num_vertices());
    IPC_TOOLKIT_PROFILE_BLOCK("compute_collision_free_stepsize");

    std::unique_ptr<BroadPhase> default_broad_phase;
    if (broad_phase == nullptr) {
        default_broad_phase = make_default_broad_phase();
        broad_phase = default_broad_phase.get();
    }

#if defined(IPC_TOOLKIT_WITH_CUDA) && defined(IPC_TOOLKIT_WITH_SCALABLE_CCD)
    // The GPU pipeline has no per-primitive thickness, so a mesh with one
    // takes the general path below, which still uses this broad phase.
    if (broad_phase->name() == "SweepAndTiniestQueue"
        && (min_distance.has_value() || !mesh.has_thickness())) {
        if (min_distance.has_value()) {
            warn_min_distance_deprecated();
        }
        if (vertices_t0.cols() != 3) {
            log_and_throw_error(
                "Sweep and Tiniest Queue is only supported in 3D!");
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
            /*min_distance=*/0.0, max_iterations, tolerance);
        if (step_size < 1.0) {
            return 0.8 * step_size;
        }
        return 1.0;
    }
#else
    // This should not be possible because SweepAndTiniestQueue is only
    // available with both CUDA and Scalable CCD.
    assert(broad_phase->name() != "SweepAndTiniestQueue");
#endif

    // Broad phase
    Candidates candidates;
    candidates.build(
        mesh, vertices_t0, vertices_t1,
        /*inflation_radius=*/0.5 * min_distance.value_or(0.0), broad_phase);

    // Narrow phase
    return candidates.compute_collision_free_stepsize(
        mesh, vertices_t0, vertices_t1, min_distance, narrow_phase_ccd);
}

// ============================================================================

bool has_intersections(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    BroadPhase* broad_phase)
{
    assert(vertices.rows() == mesh.num_vertices());
    IPC_TOOLKIT_PROFILE_BLOCK("has_intersections");

    std::unique_ptr<BroadPhase> default_broad_phase;
    if (broad_phase == nullptr) {
        default_broad_phase = make_default_broad_phase();
        broad_phase = default_broad_phase.get();
    }

    const double conservative_inflation_radius =
        1e-6 * world_bbox_diagonal_length(vertices);

    broad_phase->can_vertices_collide = mesh.can_collide;

    broad_phase->build(
        vertices, mesh.edges(), mesh.faces(), conservative_inflation_radius);

    if (vertices.cols() == 2) {
        // Need to check segment-segment intersections in 2D
        CandidateVector<EdgeEdgeCandidate> ee_candidates;

        broad_phase->detect_edge_edge_candidates(ee_candidates);
        broad_phase->clear();

        // narrow-phase using igl
        igl::predicates::exactinit();
        for (const auto& [ea_id, eb_id] : ee_candidates) {
            if (igl::predicates::segment_segment_intersect(
                    vertices.row(mesh.edges()(ea_id, 0)).head<2>(),
                    vertices.row(mesh.edges()(ea_id, 1)).head<2>(),
                    vertices.row(mesh.edges()(eb_id, 0)).head<2>(),
                    vertices.row(mesh.edges()(eb_id, 1)).head<2>())) {
                return true;
            }
        }
    } else {
        // Need to check segment-triangle intersections in 3D
        assert(vertices.cols() == 3);

        CandidateVector<EdgeFaceCandidate> ef_candidates;
        broad_phase->detect_edge_face_candidates(ef_candidates);
        broad_phase->clear();

        for (const auto& [e_id, f_id] : ef_candidates) {
            if (is_edge_intersecting_triangle(
                    vertices.row(mesh.edges()(e_id, 0)),
                    vertices.row(mesh.edges()(e_id, 1)),
                    vertices.row(mesh.faces()(f_id, 0)),
                    vertices.row(mesh.faces()(f_id, 1)),
                    vertices.row(mesh.faces()(f_id, 2)))) {
                return true;
            }
        }
    }

    return false;
}
} // namespace ipc
