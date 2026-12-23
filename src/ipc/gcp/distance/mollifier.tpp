#pragma once

#include "mollifier.hpp"

#include <ipc/distance/point_line.hpp>

namespace ipc {
template <typename Scalar, int DIM>
Scalar point_edge_mollifier(
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> p,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e0,
    Eigen::ConstRef<Eigen::Vector<Scalar, DIM>> e1,
    const Scalar& dist_sqr)
{
    const Scalar denominator = dist_sqr * MOLLIFIER_THRESHOLD_EPS;
    return Math<Scalar>::mollifier(
               ((p - e0).squaredNorm() - dist_sqr) / denominator)
        * Math<Scalar>::mollifier(
               ((p - e1).squaredNorm() - dist_sqr) / denominator);
}

template <typename Scalar>
Scalar edge_edge_mollifier(
    Eigen::ConstRef<Eigen::Vector3<Scalar>> ea0,
    Eigen::ConstRef<Eigen::Vector3<Scalar>> ea1,
    Eigen::ConstRef<Eigen::Vector3<Scalar>> eb0,
    Eigen::ConstRef<Eigen::Vector3<Scalar>> eb1,
    const std::array<HeavisideType, 4>& mtypes,
    const Scalar& dist_sqr)
{
    const Scalar da = dist_sqr * MOLLIFIER_THRESHOLD_EPS;
    const Scalar db = dist_sqr * MOLLIFIER_THRESHOLD_EPS;
    Scalar a = (mtypes[0] == HeavisideType::VARIANT)
        ? Math<Scalar>::mollifier(
              (PointEdgeDistance<Scalar, 3>::point_edge_sqr_distance(
                   ea0, eb0, eb1)
               - dist_sqr)
              / db)
        : Scalar(1.);
    Scalar b = (mtypes[1] == HeavisideType::VARIANT)
        ? Math<Scalar>::mollifier(
              (PointEdgeDistance<Scalar, 3>::point_edge_sqr_distance(
                   ea1, eb0, eb1)
               - dist_sqr)
              / db)
        : Scalar(1.);
    Scalar c = (mtypes[2] == HeavisideType::VARIANT)
        ? Math<Scalar>::mollifier(
              (PointEdgeDistance<Scalar, 3>::point_edge_sqr_distance(
                   eb0, ea0, ea1)
               - dist_sqr)
              / da)
        : Scalar(1.);
    Scalar d = (mtypes[3] == HeavisideType::VARIANT)
        ? Math<Scalar>::mollifier(
              (PointEdgeDistance<Scalar, 3>::point_edge_sqr_distance(
                   eb1, ea0, ea1)
               - dist_sqr)
              / da)
        : Scalar(1.);

    return a * b * c * d;
}

template <typename Scalar>
Scalar point_face_mollifier(
    Eigen::ConstRef<Eigen::Vector3<Scalar>> p,
    Eigen::ConstRef<Eigen::Vector3<Scalar>> e0,
    Eigen::ConstRef<Eigen::Vector3<Scalar>> e1,
    Eigen::ConstRef<Eigen::Vector3<Scalar>> e2,
    const Scalar& dist_sqr)
{
    // use point-line distance instead of point-edge distance because
    // this function vanishes if the point is outside the triangle, so
    // whenever this function is nonzero the point-edge distance equals
    // the point-line distance
    return Math<Scalar>::mollifier(
               (point_line_distance(p, e0, e1) - dist_sqr)
               / MOLLIFIER_THRESHOLD_EPS / dist_sqr)
        * Math<Scalar>::mollifier(
               (point_line_distance(p, e2, e1) - dist_sqr)
               / MOLLIFIER_THRESHOLD_EPS / dist_sqr)
        * Math<Scalar>::mollifier(
               (point_line_distance(p, e0, e2) - dist_sqr)
               / MOLLIFIER_THRESHOLD_EPS / dist_sqr);
}
} // namespace ipc