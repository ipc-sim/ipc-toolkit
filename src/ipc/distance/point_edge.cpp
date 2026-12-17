#include "point_edge.hpp"

#include <ipc/distance/distance_type.hpp>
#include <ipc/distance/point_line.hpp>
#include <ipc/distance/point_point.hpp>
#include <ipc/utils/simd.hpp>

#include <stdexcept> // std::invalid_argument

namespace ipc {

namespace detail {

    template <typename T, int DIM>
    IPC_TOOLKIT_HOST_DEVICE Eigen::Matrix<T, 3 * DIM, 3 * DIM>
    point_edge_distance_hessian(
        Eigen::ConstRef<Eigen::Vector<T, DIM>> p,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> e0,
        Eigen::ConstRef<Eigen::Vector<T, DIM>> e1,
        PointEdgeDistanceType dtype)
    {
        static_assert(DIM == 2 || DIM == 3, "point-edge is only 2D or 3D");

        if constexpr (std::is_floating_point_v<T>) {
            if (dtype == PointEdgeDistanceType::AUTO) {
                dtype = point_edge_distance_type<T, DIM>(p, e0, e1);
            }
        } else if (dtype == PointEdgeDistanceType::AUTO) {
            throw_auto_requires_explicit_dtype("point_edge_distance_hessian");
        }

        Eigen::Matrix<T, 3 * DIM, 3 * DIM> hess =
            Eigen::Matrix<T, 3 * DIM, 3 * DIM>::Zero();

        switch (dtype) {
        case PointEdgeDistanceType::P_E0:
            hess.template topLeftCorner<2 * DIM, 2 * DIM>() =
                point_point_distance_hessian<T, DIM>(p, e0);
            break;

        case PointEdgeDistanceType::P_E1: {
            const Eigen::Matrix<T, 2 * DIM, 2 * DIM> local_hess =
                point_point_distance_hessian<T, DIM>(p, e1);
            hess.template topLeftCorner<DIM, DIM>() =
                local_hess.template topLeftCorner<DIM, DIM>();
            hess.template topRightCorner<DIM, DIM>() =
                local_hess.template topRightCorner<DIM, DIM>();
            hess.template bottomLeftCorner<DIM, DIM>() =
                local_hess.template bottomLeftCorner<DIM, DIM>();
            hess.template bottomRightCorner<DIM, DIM>() =
                local_hess.template bottomRightCorner<DIM, DIM>();
            break;
        }

        case PointEdgeDistanceType::P_E:
            hess = point_line_distance_hessian<T, DIM>(p, e0, e1);
            break;

        default:
            throw_invalid_distance_type("point_edge_distance_hessian");
        }
        return hess;
    }

#define IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(T, dim)                    \
    template Eigen::Matrix<T, 3 * dim, 3 * dim>                                \
    point_edge_distance_hessian<T, dim>(                                       \
        Eigen::ConstRef<Eigen::Vector<T, dim>>,                                \
        Eigen::ConstRef<Eigen::Vector<T, dim>>,                                \
        Eigen::ConstRef<Eigen::Vector<T, dim>>, PointEdgeDistanceType)

#if IPC_TOOLKIT_INSTANTIATE_DEVICE_SCALARS
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(float, 2);
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(float, 3);
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(double, 2);
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(double, 3);
#endif
#ifdef IPC_TOOLKIT_WITH_SIMD
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(SimdBatch<float>, 2);
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(SimdBatch<float>, 3);
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(SimdBatch<double>, 2);
    IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN(SimdBatch<double>, 3);
#endif

#undef IPC_INSTANTIATE_POINT_EDGE_DISTANCE_HESSIAN

} // namespace detail

} // namespace ipc
