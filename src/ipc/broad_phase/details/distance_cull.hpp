#pragma once

#include <ipc/config.hpp>
#include <ipc/distance/edge_edge.hpp>
#include <ipc/distance/point_edge.hpp>
#include <ipc/distance/point_point.hpp>
#include <ipc/distance/point_triangle.hpp>

#include <Eigen/Core>

namespace ipc::details {

/// @brief Whether a pair of primitives with NA and NB vertex ids has an
/// exact primitive-distance test for BroadPhase::DistanceFilter.
///
/// The distance-typed candidates are covered: point-point (VV), point-edge
/// (EV, either order), edge-edge (EE), and point-triangle (FV, either
/// order). EF and FF pairs have no cheap exact distance and fall through to
/// the plain AABB result.
template <int NA, int NB>
constexpr bool has_primitive_distance_v =
    (NA <= 2 && NB <= 2) || (NA == 1 && NB == 3) || (NA == 3 && NB == 1);

/// @brief The exact squared distance between two primitives, dispatched at
/// compile time on their vertex counts.
///
/// Shared by ipc::LBVH (host) and ipc::cuda::LBVH (device): both call the
/// same ipc:: distance functions in double, so the two backends make
/// bit-identical culling decisions.
///
/// @tparam NA The first primitive's vertex count (1, 2, or 3).
/// @tparam NB The second primitive's vertex count (1, 2, or 3).
/// @tparam GetPoint Callable (Id) -> Eigen::Vector3d (2D callers pass z = 0;
/// the distances degenerate correctly).
/// @param a The first primitive's vertex ids.
/// @param b The second primitive's vertex ids.
/// @param point The vertex position accessor.
/// @return The exact squared distance between the primitives.
template <int NA, int NB, typename Id, typename GetPoint>
IPC_TOOLKIT_HOST_DEVICE inline double
primitive_distance_sq(const Id (&a)[NA], const Id (&b)[NB], GetPoint&& point)
{
    static_assert(has_primitive_distance_v<NA, NB>);
    if constexpr (NA == 1 && NB == 1) {
        return point_point_distance(point(a[0]), point(b[0]));
    } else if constexpr (NA == 2 && NB == 1) {
        return point_edge_distance(point(b[0]), point(a[0]), point(a[1]));
    } else if constexpr (NA == 1 && NB == 2) {
        return point_edge_distance(point(a[0]), point(b[0]), point(b[1]));
    } else if constexpr (NA == 2 && NB == 2) {
        return edge_edge_distance(
            point(a[0]), point(a[1]), point(b[0]), point(b[1]));
    } else if constexpr (NA == 1 && NB == 3) {
        return point_triangle_distance(
            point(a[0]), point(b[0]), point(b[1]), point(b[2]));
    } else { // NA == 3 && NB == 1
        return point_triangle_distance(
            point(b[0]), point(a[0]), point(a[1]), point(a[2]));
    }
}

/// @brief Decide whether a pair is culled by the distance filter:
/// true iff the exact double-precision distance is >= threshold_sq.
///
/// A float evaluation screens first: when the float distance exceeds four
/// times the squared threshold (twice the distance), the pair is culled
/// without touching double arithmetic -- far outside float's error for
/// these closest-point computations -- and every other pair is decided in
/// double. The screen only ever culls pairs double would also cull, so the
/// decisions are identical to a pure-double evaluation (the host path runs
/// pure double and must match bit for bit); it exists because consumer GPUs
/// execute FP64 at a fraction of FP32 throughput, and after the AABB stage
/// most surviving pairs are still far outside dhat.
///
/// @tparam NA The first primitive's vertex count (1, 2, or 3).
/// @tparam NB The second primitive's vertex count (1, 2, or 3).
/// @tparam GetPointF Callable (Id) -> Eigen::Vector3f.
/// @tparam GetPointD Callable (Id) -> Eigen::Vector3d.
/// @param a The first primitive's vertex ids.
/// @param b The second primitive's vertex ids.
/// @param point_f The single-precision vertex position accessor.
/// @param point_d The double-precision vertex position accessor.
/// @param threshold_sq The squared culling threshold.
/// @return Whether the pair's distance is at least the threshold.
template <int NA, int NB, typename Id, typename GetPointF, typename GetPointD>
IPC_TOOLKIT_HOST_DEVICE inline bool culled_by_distance(
    const Id (&a)[NA],
    const Id (&b)[NB],
    GetPointF&& point_f,
    GetPointD&& point_d,
    const double threshold_sq)
{
    const float d_f = primitive_distance_sq<NA, NB>(a, b, point_f);
    if (double(d_f) > 4 * threshold_sq) {
        return true; // far beyond the float error band
    }
    return primitive_distance_sq<NA, NB>(a, b, point_d) >= threshold_sq;
}

} // namespace ipc::details
