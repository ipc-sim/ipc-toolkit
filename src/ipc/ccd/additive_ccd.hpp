//
// NOTE: These methods are provided for reference comparison with [Li et al.
// 2021] and is not utilized by the high-level functionality. In compairson to
// Tight Inclusion CCD, this CCD method is not provably conservative and so can
// potentially produce false negatives (i.e., miss collisions) due to
// floating-point rounding error. However, it is much faster than Tight
// Inclusion CCD (>100×) and very robust due to the gaps and conservative
// rescaling used.
//

#pragma once

#include <ipc/config.hpp>
#include <ipc/ccd/narrow_phase_ccd.hpp>
#include <ipc/distance/distance_type.hpp>
#include <ipc/math/scalar_math.hpp>
#include <ipc/utils/eigen_ext.hpp>

#include <Eigen/Core>

#include <cassert>
#include <limits>
#include <type_traits>

namespace ipc {

// ----------------------------------------------------------------------------
// NarrowPhaseCCD implementation for polymorphic parameters
// ----------------------------------------------------------------------------

/// @brief Additive Continuous Collision Detection (CCD) from [Li et al. 2021].
class AdditiveCCD : public NarrowPhaseCCD {
public:
    /// The default maximum number of iterations used with Tight-Inclusion CCD.
    static constexpr long DEFAULT_MAX_ITERATIONS = 10'000'000L;
    /// Unlimitted number of iterations.
    static constexpr long UNLIMITTED_ITERATIONS = -1;
    /// The default conservative rescaling value used to avoid taking steps
    /// exactly to impact. Value choosen to based on [Li et al. 2021].
    static constexpr double DEFAULT_CONSERVATIVE_RESCALING = 0.9;
    /// The conservative rescaling used for component queries (see
    /// NarrowPhaseCCD::Mode::COMPONENT). Additive CCD terminates by advancing
    /// until the remaining gap shrinks to (1 - conservative_rescaling) times
    /// the initial gap, so a truly raw TOI (rescaling -> 1) never terminates
    /// and values above 0.99 behave badly; 0.99 is as raw as it can safely
    /// get. Component queries ignore the member value in favor of this.
    static constexpr double COMPONENT_CONSERVATIVE_RESCALING = 0.99;

    /// @brief Construct a new AdditiveCCD object.
    /// @param max_iterations The maximum number of iterations to use for the CCD algorithm. If set to UNLIMITTED_ITERATIONS, the algorithm will run until it converges.
    /// @param conservative_rescaling The conservative rescaling value used to avoid taking steps exactly to impact.
    explicit AdditiveCCD(
        const long max_iterations = UNLIMITTED_ITERATIONS,
        const double conservative_rescaling = DEFAULT_CONSERVATIVE_RESCALING);

    /// @brief Computes the time of impact between two points using continuous collision detection.
    /// @param p0_t0 The initial position of the first point.
    /// @param p1_t0 The initial position of the second point.
    /// @param p0_t1 The final position of the first point.
    /// @param p1_t1 The final position of the second point.
    /// @param[out] toi The time of impact between the two points.
    /// @param min_distance The minimum distance between two objects.
    /// @param tmax The maximum time to check for collisions.
    /// @param mode How the query is used (see NarrowPhaseCCD::Mode).
    /// @return True if a collision was detected, false otherwise.
    bool point_point_ccd(
        Eigen::ConstRef<VectorMax3d> p0_t0,
        Eigen::ConstRef<VectorMax3d> p1_t0,
        Eigen::ConstRef<VectorMax3d> p0_t1,
        Eigen::ConstRef<VectorMax3d> p1_t1,
        double& toi,
        const double min_distance = 0.0,
        const double tmax = 1.0,
        const NarrowPhaseCCD::Mode mode =
            NarrowPhaseCCD::Mode::STANDALONE) const override;

    /// @brief Computes the time of impact between a point and an edge using continuous collision detection.
    /// @param p_t0 The initial position of the point.
    /// @param e0_t0 The initial position of the first endpoint of the edge.
    /// @param e1_t0 The initial position of the second endpoint of the edge.
    /// @param p_t1 The final position of the point.
    /// @param e0_t1 The final position of the first endpoint of the edge.
    /// @param e1_t1 The final position of the second endpoint of the edge.
    /// @param[out] toi The time of impact between the point and the edge.
    /// @param min_distance The minimum distance between two objects.
    /// @param tmax The maximum time to check for collisions.
    /// @param mode How the query is used (see NarrowPhaseCCD::Mode).
    /// @return True if a collision was detected, false otherwise.
    bool point_edge_ccd(
        Eigen::ConstRef<VectorMax3d> p_t0,
        Eigen::ConstRef<VectorMax3d> e0_t0,
        Eigen::ConstRef<VectorMax3d> e1_t0,
        Eigen::ConstRef<VectorMax3d> p_t1,
        Eigen::ConstRef<VectorMax3d> e0_t1,
        Eigen::ConstRef<VectorMax3d> e1_t1,
        double& toi,
        const double min_distance = 0.0,
        const double tmax = 1.0,
        const NarrowPhaseCCD::Mode mode =
            NarrowPhaseCCD::Mode::STANDALONE) const override;

    /// @brief Computes the time of impact between a point and a triangle using continuous collision detection.
    /// @param p_t0 The initial position of the point.
    /// @param t0_t0 The initial position of the first vertex of the triangle.
    /// @param t1_t0 The initial position of the second vertex of the triangle.
    /// @param t2_t0 The initial position of the third vertex of the triangle.
    /// @param p_t1 The final position of the point.
    /// @param t0_t1 The final position of the first vertex of the triangle.
    /// @param t1_t1 The final position of the second vertex of the triangle.
    /// @param t2_t1 The final position of the third vertex of the triangle.
    /// @param[out] toi The time of impact between the point and the triangle.
    /// @param min_distance The minimum distance between two objects.
    /// @param tmax The maximum time to check for collisions.
    /// @param mode How the query is used (see NarrowPhaseCCD::Mode).
    /// @return True if a collision was detected, false otherwise.
    bool point_triangle_ccd(
        Eigen::ConstRef<Eigen::Vector3d> p_t0,
        Eigen::ConstRef<Eigen::Vector3d> t0_t0,
        Eigen::ConstRef<Eigen::Vector3d> t1_t0,
        Eigen::ConstRef<Eigen::Vector3d> t2_t0,
        Eigen::ConstRef<Eigen::Vector3d> p_t1,
        Eigen::ConstRef<Eigen::Vector3d> t0_t1,
        Eigen::ConstRef<Eigen::Vector3d> t1_t1,
        Eigen::ConstRef<Eigen::Vector3d> t2_t1,
        double& toi,
        const double min_distance = 0.0,
        const double tmax = 1.0,
        const NarrowPhaseCCD::Mode mode =
            NarrowPhaseCCD::Mode::STANDALONE) const override;

    /// @brief Computes the time of impact between two edges using continuous collision detection.
    /// @param ea0_t0 The initial position of the first endpoint of the first edge.
    /// @param ea1_t0 The initial position of the second endpoint of the first edge.
    /// @param eb0_t0 The initial position of the first endpoint of the second edge.
    /// @param eb1_t0 The initial position of the second endpoint of the second edge.
    /// @param ea0_t1 The final position of the first endpoint of the first edge.
    /// @param ea1_t1 The final position of the second endpoint of the first edge.
    /// @param eb0_t1 The final position of the first endpoint of the second edge.
    /// @param eb1_t1 The final position of the second endpoint of the second edge.
    /// @param[out] toi The time of impact between the two edges.
    /// @param min_distance The minimum distance between two objects.
    /// @param tmax The maximum time to check for collisions.
    /// @param mode How the query is used (see NarrowPhaseCCD::Mode).
    /// @return True if a collision was detected, false otherwise.
    bool edge_edge_ccd(
        Eigen::ConstRef<Eigen::Vector3d> ea0_t0,
        Eigen::ConstRef<Eigen::Vector3d> ea1_t0,
        Eigen::ConstRef<Eigen::Vector3d> eb0_t0,
        Eigen::ConstRef<Eigen::Vector3d> eb1_t0,
        Eigen::ConstRef<Eigen::Vector3d> ea0_t1,
        Eigen::ConstRef<Eigen::Vector3d> ea1_t1,
        Eigen::ConstRef<Eigen::Vector3d> eb0_t1,
        Eigen::ConstRef<Eigen::Vector3d> eb1_t1,
        double& toi,
        const double min_distance = 0.0,
        const double tmax = 1.0,
        const NarrowPhaseCCD::Mode mode =
            NarrowPhaseCCD::Mode::STANDALONE) const override;

    /// @brief Maximum number of iterations.
    long max_iterations;

private:
    /// @brief Handle a query whose initial distance is within the minimum separation.
    ///
    /// For COMPONENT_NO_ZERO_TOI queries with a positive initial distance, the
    /// minimum separation is halved until the initial distance clears it,
    /// trading separation margin for a positive TOI (mirroring Tight
    /// Inclusion's small-TOI rerun). Otherwise this reports toi = 0, at trace
    /// level for COMPONENT queries (the piecewise driver handles it by
    /// subdividing) and at warn level for STANDALONE queries.
    ///
    /// @param initial_distance_sq The squared initial distance between the objects.
    /// @param[in,out] min_distance The minimum separation (possibly reduced).
    /// @param mode How the query is used (see NarrowPhaseCCD::Mode).
    /// @param[out] toi Set to 0 when returning true.
    /// @return True if the query should return early (toi = 0), false to continue.
    bool handle_initial_proximity(
        const double initial_distance_sq,
        double& min_distance,
        const NarrowPhaseCCD::Mode mode,
        double& toi) const;

    /// @brief The conservative rescaling a query in this mode uses.
    double rescaling_for(const NarrowPhaseCCD::Mode mode) const
    {
        // As the per-piece linear CCD inside a piecewise driver, which
        // supplies its own conservative margins, we use the least
        // conservative rescaling that still terminates (see
        // COMPONENT_CONSERVATIVE_RESCALING).
        return mode == NarrowPhaseCCD::Mode::STANDALONE
            ? conservative_rescaling
            : COMPONENT_CONSERVATIVE_RESCALING;
    }
};

// ----------------------------------------------------------------------------
// Stand-alone versions callable from host or device
// ----------------------------------------------------------------------------

namespace detail {
    /// @brief What an additive CCD query found worth reporting. Device code
    /// cannot log, so the query records it here and a host caller logs it.
    struct AdditiveCCDWarnings {
        /// @brief The termination gap, (1 - η)(d - ξ) at the start.
        double gap = 0;
        /// @brief The number of iterations the query ran.
        long iterations = 0;
        /// @brief The gap was below machine epsilon, which can miss collisions.
        bool small_gap = false;
        /// @brief An unlimited query ran past AdditiveCCD::DEFAULT_MAX_ITERATIONS.
        bool slow_convergence = false;
        /// @brief The query stopped because it reached its iteration limit, not
        /// because it settled, so its time of impact is only a lower bound.
        bool reached_max_iterations = false;
    };

    /// @brief Additive CCD between two points, on host or device.
    ///
    /// The fixed-size core of AdditiveCCD::point_point_ccd().
    ///
    /// Takes the positions of ipc::additive_point_point_ccd(), already in T.
    ///
    /// @tparam T The scalar type (float or double).
    /// @tparam DIM The dimension (2 or 3).
    template <typename T, int DIM>
    IPC_TOOLKIT_HOST_DEVICE bool additive_point_point_ccd(
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p0_t0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p1_t0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p0_t1,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p1_t1,
        T& toi,
        T min_distance,
        T tmax,
        T conservative_rescaling,
        long max_iterations,
        AdditiveCCDWarnings* warnings = nullptr);

    /// @brief Additive CCD between a point and an edge, on host or device.
    ///
    /// The fixed-size core of AdditiveCCD::point_edge_ccd().
    ///
    /// Takes the positions of ipc::additive_point_edge_ccd(), already in T.
    ///
    /// @tparam T The scalar type (float or double).
    /// @tparam DIM The dimension (2 or 3).
    template <typename T, int DIM>
    IPC_TOOLKIT_HOST_DEVICE bool additive_point_edge_ccd(
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p_t0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> e0_t0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> e1_t0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p_t1,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> e0_t1,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> e1_t1,
        T& toi,
        T min_distance,
        T tmax,
        T conservative_rescaling,
        long max_iterations,
        AdditiveCCDWarnings* warnings = nullptr);

    /// @brief Additive CCD between a point and a triangle, on host or device.
    ///
    /// The fixed-size core of AdditiveCCD::point_triangle_ccd().
    ///
    /// Takes the positions of ipc::additive_point_triangle_ccd(), already in T.
    ///
    /// @tparam T The scalar type (float or double).
    template <typename T>
    IPC_TOOLKIT_HOST_DEVICE bool additive_point_triangle_ccd(
        Eigen::ConstRef<Eigen::Vector3<T>> p_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> t0_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> t1_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> t2_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> p_t1,
        Eigen::ConstRef<Eigen::Vector3<T>> t0_t1,
        Eigen::ConstRef<Eigen::Vector3<T>> t1_t1,
        Eigen::ConstRef<Eigen::Vector3<T>> t2_t1,
        T& toi,
        T min_distance,
        T tmax,
        T conservative_rescaling,
        long max_iterations,
        AdditiveCCDWarnings* warnings = nullptr);

    /// @brief Additive CCD between two edges, on host or device.
    ///
    /// The fixed-size core of AdditiveCCD::edge_edge_ccd().
    ///
    /// Takes the positions of ipc::additive_edge_edge_ccd(), already in T.
    ///
    /// @tparam T The scalar type (float or double).
    template <typename T>
    IPC_TOOLKIT_HOST_DEVICE bool additive_edge_edge_ccd(
        Eigen::ConstRef<Eigen::Vector3<T>> ea0_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> ea1_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> eb0_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> eb1_t0,
        Eigen::ConstRef<Eigen::Vector3<T>> ea0_t1,
        Eigen::ConstRef<Eigen::Vector3<T>> ea1_t1,
        Eigen::ConstRef<Eigen::Vector3<T>> eb0_t1,
        Eigen::ConstRef<Eigen::Vector3<T>> eb1_t1,
        T& toi,
        T min_distance,
        T tmax,
        T conservative_rescaling,
        long max_iterations,
        AdditiveCCDWarnings* warnings = nullptr);

    /// @brief Cast points to T, shifting them by their mean first if T is
    /// narrower than their precision S.
    ///
    /// The shift happens in S, before the cast. Casting first would round the
    /// absolute positions to T and lose bits the shift cannot recover. When T
    /// is not narrower the cast is exact, so we do not shift: it would only add
    /// rounding. We sum left to right so the host and device get the same bits.
    ///
    /// @tparam T The precision to cast to.
    /// @tparam S The precision of the points.
    /// @tparam DIM The dimension of each point.
    /// @tparam K The number of points.
    /// @param points The points to shift.
    /// @param[out] out The shifted points, in T.
    template <typename T, typename S, int DIM, int K>
    IPC_TOOLKIT_HOST_DEVICE void shift_and_cast(
        const Eigen::Vector<S, DIM> (&points)[K],
        Eigen::Vector<T, DIM> (&out)[K])
    {
        if constexpr (sizeof(T) < sizeof(S)) {
            Eigen::Vector<S, DIM> mean = points[0];
            for (int k = 1; k < K; ++k) {
                mean += points[k];
            }
            mean /= S(K);
            for (int k = 0; k < K; ++k) {
                out[k] = (points[k] - mean).template cast<T>();
            }
        } else {
            for (int k = 0; k < K; ++k) {
                out[k] = points[k].template cast<T>();
            }
        }
    }

    /// @brief The precision a query computes in: Compute, or S if it is void.
    template <typename Compute, typename S>
    using compute_t = std::conditional_t<std::is_void_v<Compute>, S, Compute>;

    /// @brief Run a query on points in precision T.
    ///
    /// Casts the points to T (shifting them first if that narrows them, see
    /// shift_and_cast()), converts the scalar parameters, runs the core, and
    /// converts the time of impact back, when there is one.
    ///
    /// @tparam T The precision to compute in.
    /// @tparam S The precision of the points and the parameters.
    /// @tparam DIM The dimension of each point.
    /// @tparam K The number of points.
    /// @param points The query's points.
    /// @param[out] toi The time of impact, when one is found.
    /// @param min_distance The minimum separation.
    /// @param tmax The latest time of impact to report.
    /// @param conservative_rescaling The rescaling, in (0, 1].
    /// @param core Callable taking the points in T, then toi, min_distance,
    ///     tmax and conservative_rescaling in T, and running the core.
    /// @return Whether the core found a collision.
    template <typename T, typename S, int DIM, int K, typename Core>
    IPC_TOOLKIT_HOST_DEVICE bool run_in(
        const Eigen::Vector<S, DIM> (&points)[K],
        S& toi,
        const S min_distance,
        const S tmax,
        const S conservative_rescaling,
        const Core& core)
    {
        Eigen::Vector<T, DIM> x[K];
        shift_and_cast(points, x);
        T toi_t = 0;
        const bool hit =
            core(x, toi_t, T(min_distance), T(tmax), T(conservative_rescaling));
        if (hit) {
            toi = S(toi_t);
        }
        return hit;
    }

    /// @brief Whether T would treat the edges of an edge-edge query as
    /// parallel at either end of the step where S would not.
    ///
    /// The edge-edge distance in a narrower precision treats edges as exactly
    /// parallel below a larger angle (see edge_edge_parallel_threshold()) and
    /// ignores the angle between them. Near contact that can misjudge the
    /// distance by far more than rounding, since the edges' separation along
    /// their length changes by up to their length times the angle, and the
    /// distance can be smaller than that. Edges parallel in both precisions
    /// are fine.
    ///
    /// @tparam T The precision a query would compute in.
    /// @tparam S The precision of the points.
    /// @param points The first edge's endpoints, then the second's, at t = 0,
    ///     and then the same at t = 1.
    /// @return Whether sin²(angle) is in [threshold(S), threshold(T)) at
    ///     either end.
    template <typename T, typename S>
    IPC_TOOLKIT_HOST_DEVICE bool
    edges_misclassified_as_parallel(const Eigen::Vector3<S> (&points)[8])
    {
        const S in_s = S(edge_edge_parallel_threshold<S>());
        const S in_t = S(edge_edge_parallel_threshold<T>());
        for (int o = 0; o < 8; o += 4) {
            const Eigen::Vector3<S> a = points[o + 1] - points[o];
            const Eigen::Vector3<S> b = points[o + 3] - points[o + 2];
            const S cx = a[1] * b[2] - a[2] * b[1];
            const S cy = a[2] * b[0] - a[0] * b[2];
            const S cz = a[0] * b[1] - a[1] * b[0];
            // sin² = |a × b|² / (|a|² |b|²), multiplied through so that a
            // zero-length edge does not count.
            const S cross_sq = cx * cx + cy * cy + cz * cz;
            const S scale = a.squaredNorm() * b.squaredNorm();
            if (cross_sq >= in_s * scale && cross_sq < in_t * scale) {
                return true;
            }
        }
        return false;
    }
} // namespace detail

/// @brief Additive CCD between two points of any dimension, on host or device.
///
/// On its own it reports toi = 0 for points starting within the minimum
/// separation, as a standalone query does.
///
/// With a Compute narrower than the positions' precision, we first shift the
/// points by their mean in the positions' precision and then cast them. Float
/// positions far from the origin lose the low bits that matter near contact,
/// and shifting before the cast keeps them.
///
/// @tparam Compute The precision to compute in, or void for the positions' own.
/// @param p0_t0 The initial position of the first point.
/// @param p1_t0 The initial position of the second point.
/// @param p0_t1 The final position of the first point.
/// @param p1_t1 The final position of the second point.
/// @param[out] toi The time of impact, when one is found.
/// @param min_distance The minimum separation.
/// @param tmax The latest time of impact to report.
/// @param conservative_rescaling The rescaling, in (0, 1].
/// @param max_iterations The iteration cap, or a negative value for none.
/// @param[out] warnings Where to record what a host should log, or null.
/// @return Whether the points come within min_distance by tmax.
template <
    typename Compute = void,
    typename DerivedP0A,
    typename DerivedP1A,
    typename DerivedP0B,
    typename DerivedP1B>
IPC_TOOLKIT_HOST_DEVICE bool additive_point_point_ccd(
    const Eigen::MatrixBase<DerivedP0A>& p0_t0,
    const Eigen::MatrixBase<DerivedP1A>& p1_t0,
    const Eigen::MatrixBase<DerivedP0B>& p0_t1,
    const Eigen::MatrixBase<DerivedP1B>& p1_t1,
    typename DerivedP0A::Scalar& toi,
    const typename DerivedP0A::Scalar min_distance,
    const typename DerivedP0A::Scalar tmax,
    const typename DerivedP0A::Scalar conservative_rescaling,
    const long max_iterations,
    detail::AdditiveCCDWarnings* warnings = nullptr)
{
    using S = typename DerivedP0A::Scalar;
    using T = detail::compute_t<Compute, S>;
    return with_dim(p0_t0, [&](const auto dim_tag) {
        constexpr int DIM = decltype(dim_tag)::value;
        const Eigen::Vector<S, DIM> points[4] = { p0_t0, p1_t0, p0_t1, p1_t1 };
        return detail::run_in<T>(
            points, toi, min_distance, tmax, conservative_rescaling,
            [&](const auto& x, T& t, const T md, const T tm, const T rs) {
                // MSVC rejects the enclosing lambda's DIM as a template
                // argument here, so we take it from x's type instead.
                using X = std::decay_t<decltype(x[0])>;
                return detail::additive_point_point_ccd<
                    T, X::RowsAtCompileTime>(
                    x[0], x[1], x[2], x[3], t, md, tm, rs, max_iterations,
                    warnings);
            });
    });
}

/// @brief Additive CCD between a point and an edge of any dimension, on host
/// or device.
///
/// On its own it reports toi = 0 for a point and an edge starting within the
/// minimum separation, as a standalone query does.
///
/// As additive_point_point_ccd(), a narrower Compute shifts the points by their
/// mean before casting them.
///
/// @tparam Compute The precision to compute in, or void for the positions' own.
/// @param p_t0 The initial position of the point.
/// @param e0_t0 The initial position of the first endpoint of the edge.
/// @param e1_t0 The initial position of the second endpoint of the edge.
/// @param p_t1 The final position of the point.
/// @param e0_t1 The final position of the first endpoint of the edge.
/// @param e1_t1 The final position of the second endpoint of the edge.
/// @param[out] toi The time of impact, when one is found.
/// @param min_distance The minimum separation.
/// @param tmax The latest time of impact to report.
/// @param conservative_rescaling The rescaling, in (0, 1].
/// @param max_iterations The iteration cap, or a negative value for none.
/// @param[out] warnings Where to record what a host should log, or null.
/// @return Whether the point and edge come within min_distance by tmax.
template <
    typename Compute = void,
    typename DerivedPA,
    typename DerivedE0A,
    typename DerivedE1A,
    typename DerivedPB,
    typename DerivedE0B,
    typename DerivedE1B>
IPC_TOOLKIT_HOST_DEVICE bool additive_point_edge_ccd(
    const Eigen::MatrixBase<DerivedPA>& p_t0,
    const Eigen::MatrixBase<DerivedE0A>& e0_t0,
    const Eigen::MatrixBase<DerivedE1A>& e1_t0,
    const Eigen::MatrixBase<DerivedPB>& p_t1,
    const Eigen::MatrixBase<DerivedE0B>& e0_t1,
    const Eigen::MatrixBase<DerivedE1B>& e1_t1,
    typename DerivedPA::Scalar& toi,
    const typename DerivedPA::Scalar min_distance,
    const typename DerivedPA::Scalar tmax,
    const typename DerivedPA::Scalar conservative_rescaling,
    const long max_iterations,
    detail::AdditiveCCDWarnings* warnings = nullptr)
{
    using S = typename DerivedPA::Scalar;
    using T = detail::compute_t<Compute, S>;
    return with_dim(p_t0, [&](const auto dim_tag) {
        constexpr int DIM = decltype(dim_tag)::value;
        const Eigen::Vector<S, DIM> points[6] = { p_t0, e0_t0, e1_t0,
                                                  p_t1, e0_t1, e1_t1 };
        return detail::run_in<T>(
            points, toi, min_distance, tmax, conservative_rescaling,
            [&](const auto& x, T& t, const T md, const T tm, const T rs) {
                // MSVC rejects the enclosing lambda's DIM as a template
                // argument here, so we take it from x's type instead.
                using X = std::decay_t<decltype(x[0])>;
                return detail::additive_point_edge_ccd<T, X::RowsAtCompileTime>(
                    x[0], x[1], x[2], x[3], x[4], x[5], t, md, tm, rs,
                    max_iterations, warnings);
            });
    });
}

/// @brief Additive CCD between a point and a triangle, on host or device.
///
/// On its own it reports toi = 0 for a point and a triangle starting within the
/// minimum separation, as a standalone query does.
///
/// As additive_point_point_ccd(), a narrower Compute shifts the points by their
/// mean before casting them.
///
/// @tparam Compute The precision to compute in, or void for the positions' own.
/// @param p_t0 The initial position of the point.
/// @param t0_t0 The initial position of the first vertex of the triangle.
/// @param t1_t0 The initial position of the second vertex of the triangle.
/// @param t2_t0 The initial position of the third vertex of the triangle.
/// @param p_t1 The final position of the point.
/// @param t0_t1 The final position of the first vertex of the triangle.
/// @param t1_t1 The final position of the second vertex of the triangle.
/// @param t2_t1 The final position of the third vertex of the triangle.
/// @param[out] toi The time of impact, when one is found.
/// @param min_distance The minimum separation.
/// @param tmax The latest time of impact to report.
/// @param conservative_rescaling The rescaling, in (0, 1].
/// @param max_iterations The iteration cap, or a negative value for none.
/// @param[out] warnings Where to record what a host should log, or null.
/// @return Whether the point and triangle come within min_distance by tmax.
template <
    typename Compute = void,
    typename DerivedPA,
    typename DerivedT0A,
    typename DerivedT1A,
    typename DerivedT2A,
    typename DerivedPB,
    typename DerivedT0B,
    typename DerivedT1B,
    typename DerivedT2B>
IPC_TOOLKIT_HOST_DEVICE bool additive_point_triangle_ccd(
    const Eigen::MatrixBase<DerivedPA>& p_t0,
    const Eigen::MatrixBase<DerivedT0A>& t0_t0,
    const Eigen::MatrixBase<DerivedT1A>& t1_t0,
    const Eigen::MatrixBase<DerivedT2A>& t2_t0,
    const Eigen::MatrixBase<DerivedPB>& p_t1,
    const Eigen::MatrixBase<DerivedT0B>& t0_t1,
    const Eigen::MatrixBase<DerivedT1B>& t1_t1,
    const Eigen::MatrixBase<DerivedT2B>& t2_t1,
    typename DerivedPA::Scalar& toi,
    const typename DerivedPA::Scalar min_distance,
    const typename DerivedPA::Scalar tmax,
    const typename DerivedPA::Scalar conservative_rescaling,
    const long max_iterations,
    detail::AdditiveCCDWarnings* warnings = nullptr)
{
    using S = typename DerivedPA::Scalar;
    using T = detail::compute_t<Compute, S>;
    const Eigen::Vector3<S> points[8] = { p_t0, t0_t0, t1_t0, t2_t0,
                                          p_t1, t0_t1, t1_t1, t2_t1 };
    return detail::run_in<T>(
        points, toi, min_distance, tmax, conservative_rescaling,
        [&](const auto& x, T& t, const T md, const T tm, const T rs) {
            return detail::additive_point_triangle_ccd<T>(
                x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], t, md, tm, rs,
                max_iterations, warnings);
        });
}

/// @brief Additive CCD between two edges, on host or device.
///
/// On its own it reports toi = 0 for edges starting within the minimum
/// separation, as a standalone query does.
///
/// As additive_point_point_ccd(), a narrower Compute shifts the points by their
/// mean before casting them. The narrower precision treats edges as parallel
/// below a larger angle than the positions' precision does, and it misjudges
/// the distance between edges in that range near contact. We leave it to the
/// caller to run those pairs in the positions' precision: they are rare, and
/// routing them inside this function would add the wider core to every kernel
/// that calls it. See detail::edges_misclassified_as_parallel().
///
/// @tparam Compute The precision to compute in, or void for the positions' own.
/// @param ea0_t0 The initial position of the first endpoint of the first edge.
/// @param ea1_t0 The initial position of the second endpoint of the first edge.
/// @param eb0_t0 The initial position of the first endpoint of the second edge.
/// @param eb1_t0 The initial position of the second endpoint of the second edge.
/// @param ea0_t1 The final position of the first endpoint of the first edge.
/// @param ea1_t1 The final position of the second endpoint of the first edge.
/// @param eb0_t1 The final position of the first endpoint of the second edge.
/// @param eb1_t1 The final position of the second endpoint of the second edge.
/// @param[out] toi The time of impact, when one is found.
/// @param min_distance The minimum separation.
/// @param tmax The latest time of impact to report.
/// @param conservative_rescaling The rescaling, in (0, 1].
/// @param max_iterations The iteration cap, or a negative value for none.
/// @param[out] warnings Where to record what a host should log, or null.
/// @return Whether the edges come within min_distance by tmax.
template <
    typename Compute = void,
    typename DerivedEA0A,
    typename DerivedEA1A,
    typename DerivedEB0A,
    typename DerivedEB1A,
    typename DerivedEA0B,
    typename DerivedEA1B,
    typename DerivedEB0B,
    typename DerivedEB1B>
IPC_TOOLKIT_HOST_DEVICE bool additive_edge_edge_ccd(
    const Eigen::MatrixBase<DerivedEA0A>& ea0_t0,
    const Eigen::MatrixBase<DerivedEA1A>& ea1_t0,
    const Eigen::MatrixBase<DerivedEB0A>& eb0_t0,
    const Eigen::MatrixBase<DerivedEB1A>& eb1_t0,
    const Eigen::MatrixBase<DerivedEA0B>& ea0_t1,
    const Eigen::MatrixBase<DerivedEA1B>& ea1_t1,
    const Eigen::MatrixBase<DerivedEB0B>& eb0_t1,
    const Eigen::MatrixBase<DerivedEB1B>& eb1_t1,
    typename DerivedEA0A::Scalar& toi,
    const typename DerivedEA0A::Scalar min_distance,
    const typename DerivedEA0A::Scalar tmax,
    const typename DerivedEA0A::Scalar conservative_rescaling,
    const long max_iterations,
    detail::AdditiveCCDWarnings* warnings = nullptr)
{
    using S = typename DerivedEA0A::Scalar;
    using T = detail::compute_t<Compute, S>;
    const Eigen::Vector3<S> points[8] = { ea0_t0, ea1_t0, eb0_t0, eb1_t0,
                                          ea0_t1, ea1_t1, eb0_t1, eb1_t1 };
    return detail::run_in<T>(
        points, toi, min_distance, tmax, conservative_rescaling,
        [&](const auto& x, T& t, const T md, const T tm, const T rs) {
            return detail::additive_edge_edge_ccd<T>(
                x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], t, md, tm, rs,
                max_iterations, warnings);
        });
}

/// @brief The additive CCD iteration of [Li et al. 2021].
///
/// Each step advances by a conservative lower bound on the time of impact,
/// η (d - ξ) / l, until the remaining gap falls below (1 - η) times the
/// initial one. The caller has already checked that the objects start
/// farther apart than ξ and that they move.
///
/// @tparam Vector The stacked positions' type, fixed-size on the device.
/// @tparam Scalar The scalar type.
/// @tparam DistanceSquared Callable (const Vector&) -> Scalar.
/// @param x The stacked initial positions (modified copy).
/// @param dx The stacked displacements, mean removed.
/// @param distance_squared The squared distance at stacked positions.
/// @param max_disp_mag The bound l on the relative displacement.
/// @param[out] toi The time of impact, when one is found.
/// @param min_distance The minimum separation ξ.
/// @param tmax The latest time of impact to report.
/// @param conservative_rescaling The rescaling η, in (0, 1].
/// @param max_iterations The iteration cap, or a negative value for none.
/// @param[out] warnings Where to record what a host should log, or null.
/// @return Whether the objects come within ξ by tmax.
template <typename Vector, typename Scalar, typename DistanceSquared>
IPC_TOOLKIT_HOST_DEVICE bool additive_ccd(
    Vector x,
    const Vector& dx,
    const DistanceSquared& distance_squared,
    const Scalar max_disp_mag,
    Scalar& toi,
    const Scalar min_distance,
    const Scalar tmax,
    const Scalar conservative_rescaling,
    const long max_iterations,
    detail::AdditiveCCDWarnings* warnings = nullptr)
{
    assert(conservative_rescaling > 0 && conservative_rescaling <= 1);

    const Scalar min_distance_sq = min_distance * min_distance;

    Scalar d_sq = distance_squared(x);
    Scalar d = numext::sqrt(d_sq);
    assert(d > min_distance);

    Scalar d_func = d_sq - min_distance_sq;
    assert(d_func > 0);
    const Scalar gap = // (d - ξ) = (d² - ξ²) / (d + ξ)
        (1 - conservative_rescaling) * d_func / (d + min_distance);
    if (warnings != nullptr) {
        warnings->gap = static_cast<double>(gap);
        warnings->small_gap = gap < std::numeric_limits<Scalar>::epsilon();
    }

    const Vector x0 = x;
    toi = 0;
    long i;
    for (i = 0; max_iterations < 0 || i < max_iterations; ++i) {
        // tₗ = η ⋅ (d - ξ) / lₚ = η ⋅ (d² - ξ²) / (lₚ ⋅ (d + ξ))
        const Scalar toi_lower_bound = conservative_rescaling * d_func
            / ((d + min_distance) * max_disp_mag);

        // We recompute x from the accumulated time instead of adding each step
        // to it. Near contact the steps are tiny next to x, so every addition
        // rounds, and in float thousands of them drift x off the trajectory.
        x = x0 + (toi + toi_lower_bound) * dx;

        d_sq = distance_squared(x);
        d = numext::sqrt(d_sq);

        d_func = d_sq - min_distance_sq;
        assert(d_func > 0);
        if (toi > 0 && d_func / (d + min_distance) < gap) {
            break; // distance (including thickness) is less than gap
        }

        toi += toi_lower_bound;
        if (toi > tmax) {
            if (warnings != nullptr) {
                warnings->iterations = i + 1;
            }
            return false; // collision occurs after tmax
        }

        if (max_iterations < 0 && i == AdditiveCCD::DEFAULT_MAX_ITERATIONS
            && warnings != nullptr) {
            warnings->slow_convergence = true;
        }
    }

    if (warnings != nullptr) {
        // A break leaves i at the iteration that settled; running out of
        // iterations leaves it at max_iterations.
        const bool ran_out = max_iterations >= 0 && i == max_iterations;
        warnings->iterations = ran_out ? i : i + 1;
        warnings->reached_max_iterations = ran_out;
    }
    return true;
}

} // namespace ipc
