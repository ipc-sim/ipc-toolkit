// The fixed-size additive CCD queries, shared by AdditiveCCD on the host and by
// device code. See additive_ccd.cpp for the algorithm's provenance.

#include "additive_ccd.hpp"

#include <ipc/distance/edge_edge.hpp>
#include <ipc/distance/point_triangle.hpp>

namespace ipc::detail {

namespace {
    template <typename T>
    IPC_TOOLKIT_HOST_DEVICE Eigen::Vector<T, 12> stack(
        Eigen::ConstRef<Eigen::Vector3<T>> a,
        Eigen::ConstRef<Eigen::Vector3<T>> b,
        Eigen::ConstRef<Eigen::Vector3<T>> c,
        Eigen::ConstRef<Eigen::Vector3<T>> d)
    {
        Eigen::Vector<T, 12> x;
        x.template segment<3>(0) = a;
        x.template segment<3>(3) = b;
        x.template segment<3>(6) = c;
        x.template segment<3>(9) = d;
        return x;
    }

    /// @brief Remove the mean of four displacements, in the order the host
    /// always summed them, so both give the same bits.
    template <typename T>
    IPC_TOOLKIT_HOST_DEVICE void subtract_mean(
        Eigen::Vector3<T>& a,
        Eigen::Vector3<T>& b,
        Eigen::Vector3<T>& c,
        Eigen::Vector3<T>& d)
    {
        const Eigen::Vector3<T> mean = (a + b + c + d) / T(4);
        a -= mean;
        b -= mean;
        c -= mean;
        d -= mean;
    }

    template <typename T> IPC_TOOLKIT_HOST_DEVICE T larger(const T a, const T b)
    {
        return a < b ? b : a;
    }

    template <typename T>
    IPC_TOOLKIT_HOST_DEVICE T smaller(const T a, const T b)
    {
        return b < a ? b : a;
    }
} // namespace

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
    const T min_distance,
    const T tmax,
    const T conservative_rescaling,
    const long max_iterations,
    AdditiveCCDWarnings* warnings)
{
    if (point_triangle_distance<T>(p_t0, t0_t0, t1_t0, t2_t0)
        <= min_distance * min_distance) {
        toi = 0;
        return true;
    }

    Eigen::Vector3<T> dp = p_t1 - p_t0;
    Eigen::Vector3<T> dt0 = t0_t1 - t0_t0;
    Eigen::Vector3<T> dt1 = t1_t1 - t1_t0;
    Eigen::Vector3<T> dt2 = t2_t1 - t2_t0;
    subtract_mean(dp, dt0, dt1, dt2);

    const T max_disp_mag = dp.norm()
        + numext::sqrt(larger(
            larger(dt0.squaredNorm(), dt1.squaredNorm()), dt2.squaredNorm()));
    if (max_disp_mag == 0) {
        return false;
    }

    const auto distance_squared = [](const Eigen::Vector<T, 12>& x) {
        return point_triangle_distance<T>(
            x.template head<3>(), x.template segment<3>(3),
            x.template segment<3>(6), x.template tail<3>());
    };

    return additive_ccd(
        stack<T>(p_t0, t0_t0, t1_t0, t2_t0), stack<T>(dp, dt0, dt1, dt2),
        distance_squared, max_disp_mag, toi, min_distance, tmax,
        conservative_rescaling, max_iterations, warnings);
}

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
    const T min_distance,
    const T tmax,
    const T conservative_rescaling,
    const long max_iterations,
    AdditiveCCDWarnings* warnings)
{
    const T min_distance_sq = min_distance * min_distance;
    if (edge_edge_distance<T>(ea0_t0, ea1_t0, eb0_t0, eb1_t0)
        <= min_distance_sq) {
        toi = 0;
        return true;
    }

    Eigen::Vector3<T> dea0 = ea0_t1 - ea0_t0;
    Eigen::Vector3<T> dea1 = ea1_t1 - ea1_t0;
    Eigen::Vector3<T> deb0 = eb0_t1 - eb0_t0;
    Eigen::Vector3<T> deb1 = eb1_t1 - eb1_t0;
    subtract_mean(dea0, dea1, deb0, deb1);

    const T max_disp_mag =
        numext::sqrt(larger(dea0.squaredNorm(), dea1.squaredNorm()))
        + numext::sqrt(larger(deb0.squaredNorm(), deb1.squaredNorm()));
    if (max_disp_mag == 0) {
        return false;
    }

    const auto distance_squared = [min_distance_sq](
                                      const Eigen::Vector<T, 12>& x) {
        const auto ea0 = x.template head<3>();
        const auto ea1 = x.template segment<3>(3);
        const auto eb0 = x.template segment<3>(6);
        const auto eb1 = x.template tail<3>();

        T d_sq = edge_edge_distance<T>(ea0, ea1, eb0, eb1);
        if (d_sq - min_distance_sq <= 0) {
            // We ensure elsewhere that every distance below d̂ is
            // positive, so these must be far-apart, nearly parallel
            // edges.
            d_sq = smaller(
                smaller((ea0 - eb0).squaredNorm(), (ea0 - eb1).squaredNorm()),
                smaller((ea1 - eb0).squaredNorm(), (ea1 - eb1).squaredNorm()));
        }
        return d_sq;
    };

    return additive_ccd(
        stack<T>(ea0_t0, ea1_t0, eb0_t0, eb1_t0),
        stack<T>(dea0, dea1, deb0, deb1), distance_squared, max_disp_mag, toi,
        min_distance, tmax, conservative_rescaling, max_iterations, warnings);
}

#define IPC_INSTANTIATE_ADDITIVE_CCD(T)                                        \
    template bool additive_point_triangle_ccd<T>(                              \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>, T&, T, T, T, long,                 \
        AdditiveCCDWarnings*);                                                 \
    template bool additive_edge_edge_ccd<T>(                                   \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>,                                    \
        Eigen::ConstRef<Eigen::Vector3<T>>, T&, T, T, T, long,                 \
        AdditiveCCDWarnings*)

#if IPC_TOOLKIT_INSTANTIATE_DEVICE_SCALARS
IPC_INSTANTIATE_ADDITIVE_CCD(float);
IPC_INSTANTIATE_ADDITIVE_CCD(double);
#endif

} // namespace ipc::detail
