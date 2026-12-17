//
// Source modified from https://github.com/ipc-sim/Codim-IPC
// under Appache-2.0 License.
//
// Modifications:
//  • remove broad phase functions
//  • refactor code to use a single implementation of the additive_ccd algorithm
//  • utilize our distance function rather than porting the Codim-IPC versions
//  • return true if the initial distance is less than the minimum distance
//  • add an explicit tmax parameter rather than relying on the initial value of
//    toi
//  • add a maximum number of iterations to limit the computation time
//
// NOTE: These methods are provided for reference comparison with [Li et al.
// 2021] and is not utilized by the high-level functionality. In compairson to
// Tight Inclusion CCD, this CCD method is not provably conservative and so can
// potentially produce false negatives (i.e., miss collisions) due to
// floating-point rounding error. However, it is much faster than Tight
// Inclusion CCD (>100×) and very robust due to the gaps and conservative
// rescaling used.
//

#include "additive_ccd.hpp"

#include <ipc/ccd/check_initial_distance.hpp>
#include <ipc/distance/edge_edge.hpp>
#include <ipc/distance/point_edge.hpp>
#include <ipc/distance/point_point.hpp>
#include <ipc/distance/point_triangle.hpp>

namespace ipc {

namespace {
    template <typename... Args> void subtract_mean(Args&... args)
    {
        constexpr double n = sizeof...(args);
        static_assert(n > 0, "At least one argument is required");

        using T = typename std::tuple_element<0, std::tuple<Args...>>::type;
        const int dim = std::get<0>(std::tuple<const Args&...>(args...)).size();

        T mean = T::Zero(dim);
        for (const T& value : { args... }) {
            mean += value;
        }
        mean /= n;

        for (T* value : { &args... }) {
            (*value) -= mean;
        }
    }

    /// @brief Log what an additive CCD query recorded.
    void log_warnings(const detail::AdditiveCCDWarnings& warnings)
    {
        if (warnings.small_gap) {
            logger().warn(
                "Small gap {:g} ≤ ε in Additive CCD can lead to missed "
                "collisions",
                warnings.gap);
        }
        if (warnings.slow_convergence) {
            logger().warn(
                "Slow convergence in Additive CCD. Perhaps the gap is too "
                "small (gap={:g})?",
                warnings.gap);
        }
    }

    VectorMax12d stack(Eigen::ConstRef<VectorMax3d> x) { return x; }

    template <typename... Args>
    VectorMax12d stack(Eigen::ConstRef<VectorMax3d> x0, const Args&... args)
    {
        VectorMax12d x(x0.size() * (1 + sizeof...(args)));
        x.head(x0.size()) = x0;
        x.tail(x0.size() * sizeof...(args)) = stack(args...);
        return x;
    }
} // namespace

AdditiveCCD::AdditiveCCD(
    const long _max_iterations, const double _conservative_rescaling)
    : max_iterations(_max_iterations)
{
    conservative_rescaling = _conservative_rescaling;
}

bool AdditiveCCD::handle_initial_proximity(
    const double initial_distance_sq,
    double& min_distance,
    const NarrowPhaseCCD::Mode mode,
    double& toi) const
{
    if (initial_distance_sq > min_distance * min_distance) {
        return false; // initial distance clears the minimum separation
    }

    const double initial_distance = std::sqrt(initial_distance_sq);
    if (mode == NarrowPhaseCCD::Mode::COMPONENT_NO_ZERO_TOI
        && initial_distance > 0) {
        // The piecewise driver cannot accept toi = 0, so we trade separation
        // margin for a positive TOI.
        min_distance =
            shrink_min_distance_below(initial_distance, min_distance);
        return false;
    }

    if (mode == NarrowPhaseCCD::Mode::COMPONENT) {
        // Expected per-piece situation: the driver's linearization error can
        // exceed the current distance; it handles toi = 0 by subdividing.
        logger().trace(
            "Initial distance {} ≤ d_min={}, returning toi=0!",
            initial_distance, min_distance);
    } else {
        logger().warn(
            "Initial distance {} ≤ d_min={}, returning toi=0!",
            initial_distance, min_distance);
    }
    toi = 0;
    return true;
}

bool AdditiveCCD::point_point_ccd(
    Eigen::ConstRef<VectorMax3d> p0_t0,
    Eigen::ConstRef<VectorMax3d> p1_t0,
    Eigen::ConstRef<VectorMax3d> p0_t1,
    Eigen::ConstRef<VectorMax3d> p1_t1,
    double& toi,
    const double min_distance,
    const double tmax,
    const NarrowPhaseCCD::Mode mode) const
{
    const int dim = p0_t0.size();
    assert(dim == p1_t0.size() && dim == p0_t1.size() && dim == p1_t1.size());

    const double initial_distance = point_point_distance(p0_t0, p1_t0);
    double adj_min_distance = min_distance;
    if (handle_initial_proximity(
            initial_distance, adj_min_distance, mode, toi)) {
        return true;
    }

    VectorMax3d dp0 = p0_t1 - p0_t0;
    VectorMax3d dp1 = p1_t1 - p1_t0;
    subtract_mean(dp0, dp1);

    const double max_disp_mag = dp0.norm() + dp1.norm();
    if (max_disp_mag == 0) {
        return false;
    }

    auto distance_squared = [dim](Eigen::ConstRef<VectorMax12d> x) {
        return point_point_distance(x.head(dim), x.tail(dim));
    };

    const VectorMax12d x = stack(p0_t0, p1_t0);
    const VectorMax12d dx = stack(dp0, dp1);

    detail::AdditiveCCDWarnings warnings;
    const bool hit = detail::additive_ccd(
        x, dx, distance_squared, max_disp_mag, toi, adj_min_distance, tmax,
        rescaling_for(mode), max_iterations, &warnings);
    log_warnings(warnings);
    return hit;
}

bool AdditiveCCD::point_edge_ccd(
    Eigen::ConstRef<VectorMax3d> p_t0,
    Eigen::ConstRef<VectorMax3d> e0_t0,
    Eigen::ConstRef<VectorMax3d> e1_t0,
    Eigen::ConstRef<VectorMax3d> p_t1,
    Eigen::ConstRef<VectorMax3d> e0_t1,
    Eigen::ConstRef<VectorMax3d> e1_t1,
    double& toi,
    const double min_distance,
    const double tmax,
    const NarrowPhaseCCD::Mode mode) const
{
    const int dim = p_t0.size();
    assert(dim == e0_t0.size() && dim == e1_t0.size());
    assert(dim == p_t1.size() && dim == e0_t1.size() && dim == e1_t1.size());

    const double initial_distance = point_edge_distance(p_t0, e0_t0, e1_t0);
    double adj_min_distance = min_distance;
    if (handle_initial_proximity(
            initial_distance, adj_min_distance, mode, toi)) {
        return true;
    }

    VectorMax3d dp = p_t1 - p_t0;
    VectorMax3d de0 = e0_t1 - e0_t0;
    VectorMax3d de1 = e1_t1 - e1_t0;
    subtract_mean(dp, de0, de1);

    const double max_disp_mag =
        dp.norm() + std::sqrt(std::max(de0.squaredNorm(), de1.squaredNorm()));
    if (max_disp_mag == 0) {
        return false;
    }

    auto distance_squared = [dim](Eigen::ConstRef<VectorMax12d> x) {
        return point_edge_distance(
            x.head(dim), x.segment(dim, dim), x.tail(dim));
    };

    const VectorMax12d x = stack(p_t0, e0_t0, e1_t0);
    const VectorMax12d dx = stack(dp, de0, de1);

    detail::AdditiveCCDWarnings warnings;
    const bool hit = detail::additive_ccd(
        x, dx, distance_squared, max_disp_mag, toi, adj_min_distance, tmax,
        rescaling_for(mode), max_iterations, &warnings);
    log_warnings(warnings);
    return hit;
}

bool AdditiveCCD::point_triangle_ccd(
    Eigen::ConstRef<Eigen::Vector3d> p_t0,
    Eigen::ConstRef<Eigen::Vector3d> t0_t0,
    Eigen::ConstRef<Eigen::Vector3d> t1_t0,
    Eigen::ConstRef<Eigen::Vector3d> t2_t0,
    Eigen::ConstRef<Eigen::Vector3d> p_t1,
    Eigen::ConstRef<Eigen::Vector3d> t0_t1,
    Eigen::ConstRef<Eigen::Vector3d> t1_t1,
    Eigen::ConstRef<Eigen::Vector3d> t2_t1,
    double& toi,
    const double min_distance,
    const double tmax,
    const NarrowPhaseCCD::Mode mode) const
{
    const double initial_distance =
        point_triangle_distance(p_t0, t0_t0, t1_t0, t2_t0);
    double adj_min_distance = min_distance;
    if (handle_initial_proximity(
            initial_distance, adj_min_distance, mode, toi)) {
        return true;
    }

    detail::AdditiveCCDWarnings warnings;
    const bool hit = detail::additive_point_triangle_ccd<double>(
        p_t0, t0_t0, t1_t0, t2_t0, p_t1, t0_t1, t1_t1, t2_t1, toi,
        adj_min_distance, tmax, rescaling_for(mode), max_iterations, &warnings);
    log_warnings(warnings);
    return hit;
}

bool AdditiveCCD::edge_edge_ccd(
    Eigen::ConstRef<Eigen::Vector3d> ea0_t0,
    Eigen::ConstRef<Eigen::Vector3d> ea1_t0,
    Eigen::ConstRef<Eigen::Vector3d> eb0_t0,
    Eigen::ConstRef<Eigen::Vector3d> eb1_t0,
    Eigen::ConstRef<Eigen::Vector3d> ea0_t1,
    Eigen::ConstRef<Eigen::Vector3d> ea1_t1,
    Eigen::ConstRef<Eigen::Vector3d> eb0_t1,
    Eigen::ConstRef<Eigen::Vector3d> eb1_t1,
    double& toi,
    const double min_distance,
    const double tmax,
    const NarrowPhaseCCD::Mode mode) const
{
    const double initial_distance =
        edge_edge_distance(ea0_t0, ea1_t0, eb0_t0, eb1_t0);
    double adj_min_distance = min_distance;
    if (handle_initial_proximity(
            initial_distance, adj_min_distance, mode, toi)) {
        return true;
    }

    detail::AdditiveCCDWarnings warnings;
    const bool hit = detail::additive_edge_edge_ccd<double>(
        ea0_t0, ea1_t0, eb0_t0, eb1_t0, ea0_t1, ea1_t1, eb0_t1, eb1_t1, toi,
        adj_min_distance, tmax, rescaling_for(mode), max_iterations, &warnings);
    log_warnings(warnings);
    return hit;
}

} // namespace ipc