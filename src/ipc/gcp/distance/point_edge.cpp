#include "point_edge.hpp"

#include <ipc/config.hpp>
#include <ipc/tangent/closest_point.hpp>
#include <ipc/utils/logger.hpp>

namespace ipc {
template <typename Scalar, int DIM>
Scalar PointEdgeDistance<Scalar, DIM>::point_edge_sqr_distance(
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e1,
    const PointEdgeDistanceType dtype)
{
    switch (dtype) {
    case PointEdgeDistanceType::P_E:
        return point_line_distance(p, e0, e1);
    case PointEdgeDistanceType::P_E0:
        return point_point_distance(p, e0);
    case PointEdgeDistanceType::P_E1:
        return point_point_distance(p, e1);
    case PointEdgeDistanceType::AUTO:
    default:
        const Eigen::Vector<Scalar, DIM> t = e1 - e0;
        const Eigen::Vector<Scalar, DIM> pos = p - e0;
        const Scalar s = pos.dot(t) / t.squaredNorm();
        return (pos - Math<Scalar>::l_ns(s) * t).squaredNorm();
    }
}

template <typename Scalar, int DIM>
Eigen::Vector<Scalar, DIM>
PointEdgeDistance<Scalar, DIM>::point_line_closest_point_direction(
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e1)
{
    const Eigen::Vector<Scalar, DIM> d = p - e0;
    const Eigen::Vector<Scalar, DIM> t = e1 - e0;
    return d - (d.dot(t) / t.squaredNorm()) * t;
}

template <typename Scalar, int DIM>
Eigen::Vector<Scalar, DIM>
PointEdgeDistance<Scalar, DIM>::point_edge_closest_point_direction(
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e1,
    const PointEdgeDistanceType dtype)
{
    switch (dtype) {
    case PointEdgeDistanceType::P_E:
        return point_line_closest_point_direction(p, e0, e1);
    case PointEdgeDistanceType::P_E0:
        return p - e0;
    case PointEdgeDistanceType::P_E1:
        return p - e1;
    case PointEdgeDistanceType::AUTO:
    default:
        Eigen::Vector<Scalar, DIM> t = e1 - e0;
        const Eigen::Vector<Scalar, DIM> pos = p - e0;
        const Scalar s = pos.dot(t) / t.squaredNorm();
        return pos - Math<Scalar>::l_ns(s) * t;
    }
}

template <int DIM>
std::tuple<Eigen::Vector<double, DIM>, Eigen::Matrix<double, DIM, 3 * DIM>>
PointEdgeDistanceDerivatives<DIM>::point_line_closest_point_direction_grad(
    Eigen::ConstRef<Eigen::Vector<double, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e1)
{
    Eigen::Vector<double, DIM> val;
    Eigen::Matrix<double, DIM, 3 * DIM> grad;
#ifdef IPC_TOOLKIT_DEBUG_AUTODIFF
    using T = ADGrad<3 * DIM>;
    ScalarBase::setVariableCount(3 * DIM);
    const Eigen::Vector<T, DIM> pT = slice_positions<T, 1, DIM>(p);
    const Eigen::Vector<T, DIM> e0T = slice_positions<T, 1, DIM>(e0, DIM);
    const Eigen::Vector<T, DIM> e1T = slice_positions<T, 1, DIM>(e1, 2 * DIM);

    const Eigen::Vector<T, DIM> out =
        PointEdgeDistance<T, DIM>::point_line_closest_point_direction(
            pT, e0T, e1T);
    for (int i = 0; i < DIM; i++) {
        val(i) = out(i).val;
        grad.row(i) = out(i).grad;
    }
#else
    const double uv = point_edge_closest_point(p, e0, e1);
    const Eigen::Vector<double, 3 * DIM> g =
        point_edge_closest_point_jacobian(p, e0, e1);

    val = (p - e0) - uv * (e1 - e0);

    grad.setZero();
    grad -= (e1 - e0) * g.transpose();
    grad.block(0, 0, DIM, DIM).diagonal().array() += 1.;
    grad.block(0, DIM, DIM, DIM).diagonal().array() += -1. + uv;
    grad.block(0, 2 * DIM, DIM, DIM).diagonal().array() -= uv;
#endif

    return std::make_tuple(val, grad);
}

template <int DIM>
std::tuple<
    Eigen::Vector<double, DIM>,
    Eigen::Matrix<double, DIM, 3 * DIM>,
    std::array<Eigen::Matrix<double, 3 * DIM, 3 * DIM>, DIM>>
PointEdgeDistanceDerivatives<DIM>::point_line_closest_point_direction_hessian(
    Eigen::ConstRef<Eigen::Vector<double, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e1)
{
    Eigen::Vector<double, DIM> val;
    Eigen::Matrix<double, DIM, 3 * DIM> grad;
    std::array<Eigen::Matrix<double, 3 * DIM, 3 * DIM>, DIM> hess;

#ifdef IPC_TOOLKIT_DEBUG_AUTODIFF
    using T = ADHessian<3 * DIM>;
    ScalarBase::setVariableCount(3 * DIM);
    Eigen::Vector<T, DIM> pT = slice_positions<T, 1, DIM>(p);
    Eigen::Vector<T, DIM> e0T = slice_positions<T, 1, DIM>(e0, DIM);
    Eigen::Vector<T, DIM> e1T = slice_positions<T, 1, DIM>(e1, 2 * DIM);

    Eigen::Vector<T, DIM> out =
        PointEdgeDistance<T, DIM>::point_line_closest_point_direction(
            pT, e0T, e1T);
    for (int i = 0; i < DIM; i++) {
        val(i) = out(i).val;
        grad.row(i) = out(i).grad;
        hess[i] = out(i).Hess;
    }
#else
    const double uv = point_edge_closest_point(p, e0, e1);
    const Eigen::Vector<double, 3 * DIM> g =
        point_edge_closest_point_jacobian(p, e0, e1);
    const Eigen::Matrix<double, 3 * DIM, 3 * DIM> h =
        point_edge_closest_point_hessian(p, e0, e1);

    val = (p - e0) - uv * (e1 - e0);

    grad.setZero();
    grad -= (e1 - e0) * g.transpose();
    grad.block(0, 0, DIM, DIM).diagonal().array() += 1.;
    grad.block(0, DIM, DIM, DIM).diagonal().array() += -1. + uv;
    grad.block(0, 2 * DIM, DIM, DIM).diagonal().array() -= uv;

    for (auto& hi : hess) {
        hi.setZero();
    }
    for (int d = 0; d < DIM; d++) {
        // wrt. uv
        hess[d] -= (e1(d) - e0(d)) * h;

        // wrt. uv & e0
        hess[d].row(DIM + d) += g.transpose();
        hess[d].col(DIM + d) += g;

        // wrt. uv & e1
        hess[d].row(2 * DIM + d) -= g.transpose();
        hess[d].col(2 * DIM + d) -= g;
    }
#endif

    return std::make_tuple(val, grad, hess);
}

template <int DIM>
std::tuple<Eigen::Vector<double, DIM>, Eigen::Matrix<double, DIM, 3 * DIM>>
PointEdgeDistanceDerivatives<DIM>::point_edge_closest_point_direction_grad(
    Eigen::ConstRef<Eigen::Vector<double, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e1,
    const PointEdgeDistanceType dtype)
{
    Eigen::Vector<double, DIM> vec;
    Eigen::Matrix<double, DIM, 3 * DIM> grad =
        Eigen::Matrix<double, DIM, 3 * DIM>::Zero();
#ifdef IPC_TOOLKIT_DEBUG_AUTODIFF
    using T = ADGrad<3 * DIM>;
    ScalarBase::setVariableCount(3 * DIM);
    Eigen::Vector<T, DIM> pT = slice_positions<T, 1, DIM>(p);
    Eigen::Vector<T, DIM> e0T = slice_positions<T, 1, DIM>(e0, DIM);
    Eigen::Vector<T, DIM> e1T = slice_positions<T, 1, DIM>(e1, 2 * DIM);

    Eigen::Vector<T, DIM> out =
        PointEdgeDistance<T, DIM>::point_edge_closest_point_direction(
            pT, e0T, e1T, dtype);
    for (int i = 0; i < DIM; i++) {
        vec(i) = out(i).val;
        grad.row(i) = out(i).grad;
    }
#else
    switch (dtype) {
    case PointEdgeDistanceType::P_E:
        std::tie(vec, grad) =
            point_line_closest_point_direction_grad(p, e0, e1);
        break;
    case PointEdgeDistanceType::P_E0:
        vec = p - e0;
        grad.leftCols(DIM).diagonal().array() = 1.;
        grad.middleCols(DIM, DIM).diagonal().array() = -1.;
        break;
    case PointEdgeDistanceType::P_E1:
        vec = p - e1;
        grad.leftCols(DIM).diagonal().array() = 1.;
        grad.middleCols(2 * DIM, DIM).diagonal().array() = -1.;
        break;
    default:
        log_and_throw_error("PointEdgeDistanceType not specified!");
    }
#endif

    return { vec, grad };
}

template <int DIM>
std::tuple<
    Eigen::Vector<double, DIM>,
    Eigen::Matrix<double, DIM, 3 * DIM>,
    std::array<Eigen::Matrix<double, 3 * DIM, 3 * DIM>, DIM>>
PointEdgeDistanceDerivatives<DIM>::point_edge_closest_point_direction_hessian(
    Eigen::ConstRef<Eigen::Vector<double, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<double, DIM>> e1,
    const PointEdgeDistanceType dtype)
{
    Eigen::Vector<double, DIM> vec;
    Eigen::Matrix<double, DIM, 3 * DIM> grad =
        Eigen::Matrix<double, DIM, 3 * DIM>::Zero();
    std::array<Eigen::Matrix<double, 3 * DIM, 3 * DIM>, DIM> hess;
    for (auto& hi : hess) {
        hi.setZero();
    }
#ifdef IPC_TOOLKIT_DEBUG_AUTODIFF
    using T = ADHessian<3 * DIM>;
    ScalarBase::setVariableCount(3 * DIM);
    Eigen::Vector<T, DIM> pT = slice_positions<T, 1, DIM>(p);
    Eigen::Vector<T, DIM> e0T = slice_positions<T, 1, DIM>(e0, DIM);
    Eigen::Vector<T, DIM> e1T = slice_positions<T, 1, DIM>(e1, 2 * DIM);

    Eigen::Vector<T, DIM> out =
        PointEdgeDistance<T, DIM>::point_edge_closest_point_direction(
            pT, e0T, e1T);

    for (int i = 0; i < DIM; i++) {
        vec(i) = out(i).val;
        grad.row(i) = out(i).grad;
        hess[i] = out(i).Hess;
    }
#else
    switch (dtype) {
    case PointEdgeDistanceType::P_E:
        std::tie(vec, grad, hess) =
            point_line_closest_point_direction_hessian(p, e0, e1);
        break;
    case PointEdgeDistanceType::P_E0:
        vec = p - e0;
        grad.leftCols(DIM).diagonal().array() = 1.;
        grad.middleCols(DIM, DIM).diagonal().array() = -1.;
        break;
    case PointEdgeDistanceType::P_E1:
        vec = p - e1;
        grad.leftCols(DIM).diagonal().array() = 1.;
        grad.middleCols(2 * DIM, DIM).diagonal().array() = -1.;
        break;
    default:
        log_and_throw_error("PointEdgeDistanceType not specified!");
    }
#endif

    return { vec, grad, hess };
}

template class PointEdgeDistance<double, 2>;
template class PointEdgeDistance<double, 3>;

template class PointEdgeDistance<ADGrad<4>, 2>;
template class PointEdgeDistance<ADHessian<4>, 2>;

template class PointEdgeDistance<ADGrad<6>, 2>;
template class PointEdgeDistance<ADHessian<6>, 2>;

template class PointEdgeDistance<ADGrad<10>, 2>;
template class PointEdgeDistance<ADHessian<10>, 2>;

template class PointEdgeDistance<ADGrad<9>, 3>;
template class PointEdgeDistance<ADHessian<9>, 3>;

template class PointEdgeDistance<ADGrad<12>, 3>;
template class PointEdgeDistance<ADHessian<12>, 3>;

template class PointEdgeDistance<ADGrad<13>, 3>;
template class PointEdgeDistance<ADHessian<13>, 3>;

#ifdef IPC_TOOLKIT_DEBUG_AUTODIFF
template class PointEdgeDistance<ADGrad<15>, 3>;
template class PointEdgeDistance<ADHessian<15>, 3>;

template class PointEdgeDistance<ADGrad<18>, 3>;
template class PointEdgeDistance<ADHessian<18>, 3>;
#endif

template class PointEdgeDistance<ADGrad<Eigen::Dynamic>, 3>;
template class PointEdgeDistance<ADHessian<Eigen::Dynamic>, 3>;

template class PointEdgeDistanceDerivatives<2>;
template class PointEdgeDistanceDerivatives<3>;
} // namespace ipc
