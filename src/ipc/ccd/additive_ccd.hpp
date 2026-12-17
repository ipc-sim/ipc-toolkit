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

#include <Eigen/Core>

#include <cassert>
#include <limits>

namespace ipc {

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
        AdditiveCCDWarnings* warnings = nullptr)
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

} // namespace ipc
