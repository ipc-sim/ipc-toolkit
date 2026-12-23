#pragma once

#include <ipc/config.hpp>
#include <ipc/distance/edge_edge.hpp>
#include <ipc/distance/point_edge.hpp>
#include <ipc/distance/point_point.hpp>
#include <ipc/distance/point_triangle.hpp>
#include <ipc/math/scalar_math.hpp>

#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <limits>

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
/// same ipc:: distance functions in double, so the two backends agree up to
/// floating-point contraction (compilers may fuse a * b + c into an FMA,
/// nvcc does by default, so a pair within an ulp of the threshold can land
/// on either side on a given backend).
///
/// @tparam NA The first primitive's vertex count (1, 2, or 3).
/// @tparam NB The second primitive's vertex count (1, 2, or 3).
/// @tparam GetPoint Callable (Id) -> Eigen::Vector3d (2D callers pass z = 0;
/// the distances degenerate correctly).
/// @param a The first primitive's vertex ids.
/// @param b The second primitive's vertex ids.
/// @param point The vertex position accessor.
/// @return The exact squared distance between the primitives, in the scalar
///         type of the points.
template <int NA, int NB, typename Id, typename GetPoint>
IPC_TOOLKIT_HOST_DEVICE inline auto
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
/// A float evaluation screens first, measured from a pair-local origin:
/// every vertex is shifted by the pair's first vertex in double before the
/// cast, so the float rounding error scales with the pair's extent s rather
/// than its distance from the world origin (float error is absolute -- a
/// screen on world coordinates breaks down once FLT_EPSILON * |x| is
/// comparable to the threshold, e.g. a scene sitting at an offset of 1e3
/// with dhat = 1e-5). A pair whose float distance exceeds the threshold by
/// more than a slack proportional to s is culled without touching double
/// arithmetic; every other pair is decided in double, identically to the
/// host path. The screen exists because consumer GPUs execute FP64 at a
/// fraction of FP32 throughput, and after the AABB stage most surviving
/// pairs are still far outside dhat.
///
/// The slack constant is an engineering bound on the float closest-point
/// rounding error (validated by sweeping the conditioning in the tests), not
/// a derived certificate. It only holds for well-conditioned pairs, so three
/// kinds are never screened and always go to double:
/// - Edge-edge pairs that float classifies as nearly parallel:
///   edge_edge_distance_type's parallel threshold scales with the
///   precision's epsilon, so float and double can take different branches
///   there and the float distance may overestimate by ~sin(theta) times the
///   edge length.
/// - Point-triangle pairs whose triangle is a sliver relative to the pair.
/// - Point-edge pairs whose edge is short relative to the pair.
///
/// @tparam NA The first primitive's vertex count (1, 2, or 3).
/// @tparam NB The second primitive's vertex count (1, 2, or 3).
/// @tparam GetPointD Callable (Id) -> Eigen::Vector3d.
/// @param a The first primitive's vertex ids.
/// @param b The second primitive's vertex ids.
/// @param point_d The double-precision vertex position accessor.
/// @param threshold_sq The squared culling threshold; negative means no
///        culling, so no pair is culled and point_d is never called.
/// @return Whether the pair's distance is at least the threshold.
template <int NA, int NB, typename Id, typename GetPointD>
IPC_TOOLKIT_HOST_DEVICE inline bool culled_by_distance(
    const Id (&a)[NA],
    const Id (&b)[NB],
    GetPointD&& point_d,
    const double threshold_sq)
{
    static_assert(has_primitive_distance_v<NA, NB>);

    if (threshold_sq < 0) {
        return false;
    }

    // Pair-local float positions: subtract in double, then cast.
    const Eigen::Vector3d origin = point_d(a[0]);
    Eigen::Vector3f local[NA + NB];
    float s = 0; // the pair's extent: max |coordinate| of any local vertex
    for (int i = 0; i < NA; i++) {
        local[i] = (point_d(a[i]) - origin).template cast<float>();
        s = std::max(s, local[i].cwiseAbs().maxCoeff());
    }
    for (int j = 0; j < NB; j++) {
        local[NA + j] = (point_d(b[j]) - origin).template cast<float>();
        s = std::max(s, local[NA + j].cwiseAbs().maxCoeff());
    }

    bool screen = true;
    if constexpr (NA == 2 && NB == 2) {
        // Skip the screen when float sits within 8x of
        // edge_edge_distance_type's float parallel threshold: the float
        // cross product's own rounding noise (~4 eps * a * c) straddles
        // that threshold, so only a comfortably larger value certifies
        // that float and double classify the pair the same way.
        constexpr float PARALLEL_THRESHOLD_F = static_cast<float>(
            2.5e-16
            * (static_cast<double>(std::numeric_limits<float>::epsilon())
               / std::numeric_limits<double>::epsilon()));
        const Eigen::Vector3f u = local[1] - local[0];
        const Eigen::Vector3f v = local[3] - local[2];
        screen = u.cross(v).squaredNorm()
            >= 8 * PARALLEL_THRESHOLD_F * u.squaredNorm() * v.squaredNorm();
    } else if constexpr (NA * NB == 3) {
        // A sliver's normal is the float cross product of two nearly parallel
        // edges, so it cancels and the point-plane distance's error grows like
        // s² / |n|. We skip the screen below |n| = 2e-2 s², where that error
        // reaches about 8 eps s, an eighth of K.
        constexpr int T0 = NA == 3 ? 0 : 1; // the triangle's first vertex
        const Eigen::Vector3f n =
            (local[T0 + 1] - local[T0]).cross(local[T0 + 2] - local[T0]);
        const float s2 = s * s;
        screen = n.squaredNorm() >= 4e-4f * s2 * s2;
    } else if constexpr (NA * NB == 2) {
        // The point-line distance divides by the edge's length, so its error
        // grows like s / |e|. We skip the screen below |e| = 4e-2 s, where
        // that error reaches about 8 eps s.
        constexpr int E0 = NA == 2 ? 0 : 1; // the edge's first vertex
        screen = (local[E0 + 1] - local[E0]).squaredNorm() >= 1.6e-3f * s * s;
    }

    if (screen) {
        const auto point_f = [&](const int k) -> const Eigen::Vector3f& {
            return local[k];
        };
        int la[NA], lb[NB];
        for (int i = 0; i < NA; i++) {
            la[i] = i;
        }
        for (int j = 0; j < NB; j++) {
            lb[j] = NA + j;
        }
        const float d_f = primitive_distance_sq<NA, NB>(la, lb, point_f);
        // K bounds the float rounding of the closest-point computation in
        // units of FLT_EPSILON * s; edge-edge needs more headroom for its
        // clamp-branch sensitivity.
        constexpr double K = (NA == 2 && NB == 2) ? 256 : 64;
        const double r = numext::sqrt(threshold_sq)
            + K * double(std::numeric_limits<float>::epsilon()) * double(s);
        if (double(d_f) > r * r) {
            return true; // beyond the float error band around the threshold
        }
    }

    return primitive_distance_sq<NA, NB>(a, b, point_d) >= threshold_sq;
}

} // namespace ipc::details
