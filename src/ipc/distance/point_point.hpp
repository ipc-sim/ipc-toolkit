#pragma once

#include <ipc/config.hpp>
#include <ipc/utils/eigen_ext.hpp>

#include <cassert>

namespace ipc {

namespace detail {
    /// @brief Compute the distance between two points.
    /// @note The distance is actually squared distance.
    /// @tparam T The scalar type.
    /// @tparam DIM The dimension (2 or 3).
    /// @param p0 The first point.
    /// @param p1 The second point.
    /// @return The distance between p0 and p1.
    template <typename T, int DIM>
    IPC_TOOLKIT_HOST_DEVICE inline T point_point_distance(
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p1)
    {
        static_assert(DIM == 2 || DIM == 3, "point-point is only 2D or 3D");
        return (p1 - p0).squaredNorm();
    }

    /// @brief Compute the gradient of the distance between two points.
    /// @note The distance is actually squared distance.
    /// @tparam T The scalar type.
    /// @tparam DIM The dimension (2 or 3).
    /// @param p0 The first point.
    /// @param p1 The second point.
    /// @return The computed gradient.
    template <typename T, int DIM>
    IPC_TOOLKIT_HOST_DEVICE inline Eigen::Vector<T, 2 * DIM>
    point_point_distance_gradient(
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p1)
    {
        static_assert(DIM == 2 || DIM == 3, "point-point is only 2D or 3D");
        Eigen::Vector<T, 2 * DIM> grad;
        grad.template head<DIM>() = T(2) * (p0 - p1);
        grad.template tail<DIM>() = -grad.template head<DIM>();
        return grad;
    }

    /// @brief Compute the hessian of the distance between two points.
    /// @note The distance is actually squared distance.
    /// @tparam T The scalar type.
    /// @tparam DIM The dimension (2 or 3).
    /// @param p0 The first point.
    /// @param p1 The second point.
    /// @return The computed hessian.
    template <typename T, int DIM>
    IPC_TOOLKIT_HOST_DEVICE inline Eigen::Matrix<T, 2 * DIM, 2 * DIM>
    point_point_distance_hessian(
        [[maybe_unused]] Eigen::ConstRef<Eigen::Vector<T, DIM>> p0,
        [[maybe_unused]] Eigen::ConstRef<Eigen::Vector<T, DIM>> p1)
    {
        static_assert(DIM == 2 || DIM == 3, "point-point is only 2D or 3D");
        const Eigen::Matrix<T, DIM, DIM> I2 =
            T(2) * Eigen::Matrix<T, DIM, DIM>::Identity();
        Eigen::Matrix<T, 2 * DIM, 2 * DIM> hess;
        hess.template topLeftCorner<DIM, DIM>() = I2;
        hess.template bottomRightCorner<DIM, DIM>() = I2;
        hess.template topRightCorner<DIM, DIM>() = -I2;
        hess.template bottomLeftCorner<DIM, DIM>() = -I2;
        return hess;
    }
} // namespace detail

/// @brief Compute the distance between two points.
///
/// @note The distance is actually squared distance.
/// @param p0 The first point.
/// @param p1 The second point.
/// @return The distance between p0 and p1.
template <typename DerivedP0, typename DerivedP1>
IPC_TOOLKIT_HOST_DEVICE inline auto point_point_distance(
    const Eigen::MatrixBase<DerivedP0>& p0,
    const Eigen::MatrixBase<DerivedP1>& p1)
{
    using T = typename DerivedP0::Scalar;

    if constexpr (dim_v<DerivedP0> == 2) {
        return detail::point_point_distance<T, 2>(p0, p1);
    } else if constexpr (dim_v<DerivedP0> == 3) {
        return detail::point_point_distance<T, 3>(p0, p1);
    } else if (p0.size() == 2) {
        return detail::point_point_distance<T, 2>(p0, p1);
    } else {
        assert(p0.size() == 3);
        return detail::point_point_distance<T, 3>(p0, p1);
    }
}

/// @brief Compute the gradient of the distance between two points.
///
/// @note The distance is actually squared distance.
/// @param p0 The first point.
/// @param p1 The second point.
/// @return The computed gradient.
template <typename DerivedP0, typename DerivedP1>
IPC_TOOLKIT_HOST_DEVICE inline auto point_point_distance_gradient(
    const Eigen::MatrixBase<DerivedP0>& p0,
    const Eigen::MatrixBase<DerivedP1>& p1)
{
    using T = typename DerivedP0::Scalar;
    if constexpr (dim_v<DerivedP0> == 2) {
        return detail::point_point_distance_gradient<T, 2>(p0, p1);
    } else if constexpr (dim_v<DerivedP0> == 3) {
        return detail::point_point_distance_gradient<T, 3>(p0, p1);
    } else if (p0.size() == 2) {
        return VectorMax6<T>(
            detail::point_point_distance_gradient<T, 2>(p0, p1));
    } else {
        assert(p0.size() == 3);
        return VectorMax6<T>(
            detail::point_point_distance_gradient<T, 3>(p0, p1));
    }
}

/// @brief Compute the hessian of the distance between two points.
///
/// @note The distance is actually squared distance.
/// @param p0 The first point.
/// @param p1 The second point.
/// @return The computed hessian.
template <typename DerivedP0, typename DerivedP1>
IPC_TOOLKIT_HOST_DEVICE inline auto point_point_distance_hessian(
    const Eigen::MatrixBase<DerivedP0>& p0,
    const Eigen::MatrixBase<DerivedP1>& p1)
{
    using T = typename DerivedP0::Scalar;
    if constexpr (dim_v<DerivedP0> == 2) {
        return detail::point_point_distance_hessian<T, 2>(p0, p1);
    } else if constexpr (dim_v<DerivedP0> == 3) {
        return detail::point_point_distance_hessian<T, 3>(p0, p1);
    } else if (p0.size() == 2) {
        return MatrixMax6<T>(
            detail::point_point_distance_hessian<T, 2>(p0, p1));
    } else {
        assert(p0.size() == 3);
        return MatrixMax6<T>(
            detail::point_point_distance_hessian<T, 3>(p0, p1));
    }
}

} // namespace ipc
