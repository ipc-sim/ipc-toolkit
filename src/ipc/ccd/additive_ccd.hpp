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
#include <ipc/math/scalar_math.hpp>
#include <ipc/utils/eigen_ext.hpp>

#include <Eigen/Core>

#include <cassert>
#include <limits>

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
        /// @brief The gap was below machine epsilon, which can miss collisions.
        bool small_gap = false;
        /// @brief An unlimited query ran past AdditiveCCD::DEFAULT_MAX_ITERATIONS.
        bool slow_convergence = false;
    };

    /// @brief Additive CCD between two points, on host or device.
    ///
    /// The fixed-size core of AdditiveCCD::point_point_ccd(); see
    /// additive_point_triangle_ccd().
    ///
    /// @tparam T The scalar type (float or double).
    /// @tparam DIM The dimension (2 or 3).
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
    /// The fixed-size core of AdditiveCCD::point_edge_ccd(); see
    /// additive_point_triangle_ccd().
    ///
    /// @tparam T The scalar type (float or double).
    /// @tparam DIM The dimension (2 or 3).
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
    /// The fixed-size core of AdditiveCCD::point_triangle_ccd(), which calls
    /// it after handling its query mode. On its own it reports toi = 0 for
    /// objects starting within the minimum separation, as a standalone query
    /// does.
    ///
    /// @tparam T The scalar type (float or double).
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
    /// The fixed-size core of AdditiveCCD::edge_edge_ccd(); see
    /// additive_point_triangle_ccd().
    ///
    /// @tparam T The scalar type (float or double).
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
} // namespace detail

/// @brief Additive CCD between two points of any dimension, on host or device.
///
/// Dispatches to the fixed-size core detail::additive_point_point_ccd() on the
/// points' dimension, which is read at run time when the types leave it open.
///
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
    using T = typename DerivedP0A::Scalar;

    if constexpr (dim_v<DerivedP0A> == 2) {
        return detail::additive_point_point_ccd<T, 2>(
            p0_t0, p1_t0, p0_t1, p1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    } else if constexpr (dim_v<DerivedP0A> == 3) {
        return detail::additive_point_point_ccd<T, 3>(
            p0_t0, p1_t0, p0_t1, p1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    } else if (p0_t0.size() == 2) {
        return detail::additive_point_point_ccd<T, 2>(
            p0_t0, p1_t0, p0_t1, p1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    } else {
        assert(p0_t0.size() == 3);
        return detail::additive_point_point_ccd<T, 3>(
            p0_t0, p1_t0, p0_t1, p1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    }
}

/// @brief Additive CCD between a point and an edge of any dimension, on host
/// or device.
///
/// Dispatches to the fixed-size core detail::additive_point_edge_ccd() on the
/// points' dimension, which is read at run time when the types leave it open.
///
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
    using T = typename DerivedPA::Scalar;

    if constexpr (dim_v<DerivedPA> == 2) {
        return detail::additive_point_edge_ccd<T, 2>(
            p_t0, e0_t0, e1_t0, p_t1, e0_t1, e1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    } else if constexpr (dim_v<DerivedPA> == 3) {
        return detail::additive_point_edge_ccd<T, 3>(
            p_t0, e0_t0, e1_t0, p_t1, e0_t1, e1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    } else if (p_t0.size() == 2) {
        return detail::additive_point_edge_ccd<T, 2>(
            p_t0, e0_t0, e1_t0, p_t1, e0_t1, e1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    } else {
        assert(p_t0.size() == 3);
        return detail::additive_point_edge_ccd<T, 3>(
            p_t0, e0_t0, e1_t0, p_t1, e0_t1, e1_t1, toi, min_distance, tmax,
            conservative_rescaling, max_iterations, warnings);
    }
}

/// @brief Additive CCD between a point and a triangle, on host or device.
///
/// Deduces the scalar type from the arguments and forwards to the fixed-size
/// core detail::additive_point_triangle_ccd().
///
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
    return detail::additive_point_triangle_ccd<typename DerivedPA::Scalar>(
        p_t0, t0_t0, t1_t0, t2_t0, p_t1, t0_t1, t1_t1, t2_t1, toi, min_distance,
        tmax, conservative_rescaling, max_iterations, warnings);
}

/// @brief Additive CCD between two edges, on host or device.
///
/// Deduces the scalar type from the arguments and forwards to the fixed-size
/// core detail::additive_edge_edge_ccd().
///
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
    return detail::additive_edge_edge_ccd<typename DerivedEA0A::Scalar>(
        ea0_t0, ea1_t0, eb0_t0, eb1_t0, ea0_t1, ea1_t1, eb0_t1, eb1_t1, toi,
        min_distance, tmax, conservative_rescaling, max_iterations, warnings);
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

    toi = 0;
    for (long i = 0; max_iterations < 0 || i < max_iterations; ++i) {
        // tₗ = η ⋅ (d - ξ) / lₚ = η ⋅ (d² - ξ²) / (lₚ ⋅ (d + ξ))
        const Scalar toi_lower_bound = conservative_rescaling * d_func
            / ((d + min_distance) * max_disp_mag);

        x += toi_lower_bound * dx;

        d_sq = distance_squared(x);
        d = numext::sqrt(d_sq);

        d_func = d_sq - min_distance_sq;
        assert(d_func > 0);
        if (toi > 0 && d_func / (d + min_distance) < gap) {
            break; // distance (including thickness) is less than gap
        }

        toi += toi_lower_bound;
        if (toi > tmax) {
            return false; // collision occurs after tmax
        }

        if (max_iterations < 0 && i == AdditiveCCD::DEFAULT_MAX_ITERATIONS
            && warnings != nullptr) {
            warnings->slow_convergence = true;
        }
    }

    return true;
}

} // namespace ipc
