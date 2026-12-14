#include "point_static_plane.hpp"

#include <ipc/ccd/check_initial_distance.hpp>
#include <ipc/distance/point_plane.hpp>
#include <ipc/utils/logger.hpp>

#include <array>

namespace ipc {

inline bool is_in_01(double x) { return 0 <= x && x <= 1; }

bool point_static_plane_ccd(
    Eigen::ConstRef<VectorMax3d> p_t0,
    Eigen::ConstRef<VectorMax3d> p_t1,
    Eigen::ConstRef<VectorMax3d> plane_origin,
    Eigen::ConstRef<VectorMax3d> plane_normal,
    double& toi,
    const double conservative_rescaling,
    const double min_distance)
{
    static constexpr double SMALL_TOI = 1e-6;

    assert(p_t1.size() == p_t0.size());
    assert(plane_origin.size() == p_t0.size());
    assert(plane_normal.size() == p_t0.size());
    assert(min_distance >= 0);

    const double initial_distance =
        sqrt(point_plane_distance(p_t0, plane_origin, plane_normal));

    if (check_initial_distance(initial_distance, min_distance, toi)) {
        return true;
    }

    // The times at which the point is d from the plane, on either side. Motion
    // parallel to the plane gives ±∞ or NaN, which are never in [0, 1].
    auto compute_toi = [&](double d) -> double {
        return (d * plane_normal.norm() + plane_normal.dot(plane_origin - p_t0))
            / plane_normal.dot(p_t1 - p_t0);
    };
    auto earliest_toi = [&compute_toi](double d, double& t) -> bool {
        const std::array<double, 2> tois { { compute_toi(d),
                                             compute_toi(-d) } };
        bool found = false;
        for (const double t_d : tois) {
            if (is_in_01(t_d) && (!found || t_d < t)) {
                t = t_d;
                found = true;
            }
        }
        return found;
    };

    // We stop short of the minimum distance by the rescaled fraction of the
    // gap beyond it, which is the whole gap when min_distance is zero.
    const double min_effective_distance = min_distance
        + (1.0 - conservative_rescaling) * (initial_distance - min_distance);
    assert(min_effective_distance < initial_distance);

    bool is_impacting = earliest_toi(min_effective_distance, toi);

    if (is_impacting && toi < SMALL_TOI) {
        is_impacting = earliest_toi(min_distance, toi);
        if (is_impacting) {
            toi *= conservative_rescaling;
            if (toi == 0) {
                logger().warn(
                    "Point-static plane CCD is overly conservative (toi={:g} "
                    "and trajectory_length={:g}, but initial_distance={:g})!",
                    toi, (p_t1 - p_t0).norm(), initial_distance);
            }
        }
    }

    return is_impacting;
}

} // namespace ipc
