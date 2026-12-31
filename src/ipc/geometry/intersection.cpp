#include "intersection.hpp"

#include <ipc/config.hpp>
#include <ipc/utils/eigen_ext.hpp>

#include <Eigen/Geometry>
#include <igl/predicates/exactinit.h>
#include <igl/predicates/orient2d.h>
#include <igl/predicates/orient3d.h>
#include <igl/predicates/segment_segment_intersect.h>

#include <algorithm>
#include <cmath>
#include <limits>

#ifdef IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION
#include <rational/rational.hpp>
#else
#include <ipc/distance/exact_vector.hpp>
#endif

namespace ipc {

namespace {
    Eigen::RowVector2d
    project_2d(Eigen::ConstRef<Eigen::Vector3d> p, const int drop_axis)
    {
        switch (drop_axis) {
        case 0:
            return Eigen::RowVector2d(p[1], p[2]);
        case 1:
            return Eigen::RowVector2d(p[2], p[0]);
        default:
            return Eigen::RowVector2d(p[0], p[1]);
        }
    }

    bool point_in_triangle_2d(
        const Eigen::RowVector2d& p,
        const Eigen::RowVector2d& a,
        const Eigen::RowVector2d& b,
        const Eigen::RowVector2d& c,
        const igl::Orientation tri_ori)
    {
        const auto o0 = igl::predicates::orient2d(a, b, p);
        if (o0 != igl::Orientation::COLLINEAR && o0 != tri_ori) {
            return false;
        }
        const auto o1 = igl::predicates::orient2d(b, c, p);
        if (o1 != igl::Orientation::COLLINEAR && o1 != tri_ori) {
            return false;
        }
        const auto o2 = igl::predicates::orient2d(c, a, p);
        return o2 == igl::Orientation::COLLINEAR || o2 == tri_ori;
    }

    /// @brief Exact intersection test when both edge endpoints are coplanar
    ///        with the triangle (or when the triangle itself is degenerate).
    bool coplanar_edge_triangle_intersection(
        Eigen::ConstRef<Eigen::Vector3d> e0,
        Eigen::ConstRef<Eigen::Vector3d> e1,
        Eigen::ConstRef<Eigen::Vector3d> t0,
        Eigen::ConstRef<Eigen::Vector3d> t1,
        Eigen::ConstRef<Eigen::Vector3d> t2)
    {
        // Find a coordinate plane on which the triangle projects with nonzero
        // area; on that plane the projection is an exact bijection.
        for (int drop_axis = 0; drop_axis < 3; ++drop_axis) {
            const Eigen::RowVector2d pt0 = project_2d(t0, drop_axis);
            const Eigen::RowVector2d pt1 = project_2d(t1, drop_axis);
            const Eigen::RowVector2d pt2 = project_2d(t2, drop_axis);
            const auto tri_ori = igl::predicates::orient2d(pt0, pt1, pt2);
            if (tri_ori == igl::Orientation::COLLINEAR) {
                continue;
            }

            const Eigen::RowVector2d pe0 = project_2d(e0, drop_axis);
            const Eigen::RowVector2d pe1 = project_2d(e1, drop_axis);

            return point_in_triangle_2d(pe0, pt0, pt1, pt2, tri_ori)
                || point_in_triangle_2d(pe1, pt0, pt1, pt2, tri_ori)
                || igl::predicates::segment_segment_intersect(
                       pe0, pe1, pt0, pt1)
                || igl::predicates::segment_segment_intersect(
                       pe0, pe1, pt1, pt2)
                || igl::predicates::segment_segment_intersect(
                       pe0, pe1, pt2, pt0);
        }

        // Degenerate (collinear or point) triangle: reduce to its extreme 3D
        // segment endpoints along any axis where the vertices vary.
        Eigen::Vector3d s0 = t0;
        Eigen::Vector3d s1 = t0;
        for (int axis = 0; axis < 3; ++axis) {
            if (t0[axis] == t1[axis] && t0[axis] == t2[axis]) {
                continue;
            }
            if (t1[axis] < s0[axis]) {
                s0 = t1;
            }
            if (t2[axis] < s0[axis]) {
                s0 = t2;
            }
            if (t1[axis] > s1[axis]) {
                s1 = t1;
            }
            if (t2[axis] > s1[axis]) {
                s1 = t2;
            }
            break;
        }

        // Skew 3D segments cannot intersect.
        if (igl::predicates::orient3d(
                e0, e1, Eigen::ConstRef<Eigen::Vector3d>(s0),
                Eigen::ConstRef<Eigen::Vector3d>(s1))
            != igl::Orientation::COPLANAR) {
            return false;
        }

        // Disjoint 3D bounding boxes cannot intersect.
        for (int axis = 0; axis < 3; ++axis) {
            const double e_min = std::min(e0[axis], e1[axis]);
            const double e_max = std::max(e0[axis], e1[axis]);
            const double s_min = std::min(s0[axis], s1[axis]);
            const double s_max = std::max(s0[axis], s1[axis]);
            if (e_max < s_min || s_max < e_min) {
                return false;
            }
        }

        // Coplanar 3D segments with overlapping bounding boxes intersect iff
        // all three axis-aligned 2D projections intersect.
        for (int drop_axis = 0; drop_axis < 3; ++drop_axis) {
            if (!igl::predicates::segment_segment_intersect(
                    project_2d(e0, drop_axis), project_2d(e1, drop_axis),
                    project_2d(s0, drop_axis), project_2d(s1, drop_axis))) {
                return false;
            }
        }
        return true;
    }
} // namespace

#ifdef IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION
namespace {
    bool edge_intersecting_triangle_rational(
        Eigen::ConstRef<Eigen::Vector3d> e0_float,
        Eigen::ConstRef<Eigen::Vector3d> e1_float,
        Eigen::ConstRef<Eigen::Vector3d> t0_float,
        Eigen::ConstRef<Eigen::Vector3d> t1_float,
        Eigen::ConstRef<Eigen::Vector3d> t2_float,
        double& _u,
        double& _v,
        double& _t)
    {
        using namespace rational;

        typedef Eigen::Matrix<
            Rational, 3, 1, Eigen::ColMajor | Eigen::DontAlign>
            Vector3r;

        Vector3r e0, e1, t0, t1, t2;

        for (int d = 0; d < 3; ++d) {
            e0[d] = e0_float[d];
            e1[d] = e1_float[d];

            t0[d] = t0_float[d];
            t1[d] = t1_float[d];
            t2[d] = t2_float[d];
        }

        const Rational d = e0[0] * t0[1] * t1[2] - e0[0] * t0[1] * t2[2]
            - e0[0] * t0[2] * t1[1] + e0[0] * t0[2] * t2[1]
            + e0[0] * t1[1] * t2[2] - e0[0] * t1[2] * t2[1]
            - e0[1] * t0[0] * t1[2] + e0[1] * t0[0] * t2[2]
            + e0[1] * t0[2] * t1[0] - e0[1] * t0[2] * t2[0]
            - e0[1] * t1[0] * t2[2] + e0[1] * t1[2] * t2[0]
            + e0[2] * t0[0] * t1[1] - e0[2] * t0[0] * t2[1]
            - e0[2] * t0[1] * t1[0] + e0[2] * t0[1] * t2[0]
            + e0[2] * t1[0] * t2[1] - e0[2] * t1[1] * t2[0]
            - e1[0] * t0[1] * t1[2] + e1[0] * t0[1] * t2[2]
            + e1[0] * t0[2] * t1[1] - e1[0] * t0[2] * t2[1]
            - e1[0] * t1[1] * t2[2] + e1[0] * t1[2] * t2[1]
            + e1[1] * t0[0] * t1[2] - e1[1] * t0[0] * t2[2]
            - e1[1] * t0[2] * t1[0] + e1[1] * t0[2] * t2[0]
            + e1[1] * t1[0] * t2[2] - e1[1] * t1[2] * t2[0]
            - e1[2] * t0[0] * t1[1] + e1[2] * t0[0] * t2[1]
            + e1[2] * t0[1] * t1[0] - e1[2] * t0[1] * t2[0]
            - e1[2] * t1[0] * t2[1] + e1[2] * t1[1] * t2[0];
        if (d.sign() == 0) {
            // Defensive fallback: edge_triangle_intersection handles coplanar
            // and degenerate inputs before calling this helper.
            return coplanar_edge_triangle_intersection(
                e0_float, e1_float, t0_float, t1_float, t2_float);
        }

        // t is the parametric coordinate for the edge
        const Rational t = (e0[0] * t0[1] * t1[2] - e0[0] * t0[1] * t2[2]
                            - e0[0] * t0[2] * t1[1] + e0[0] * t0[2] * t2[1]
                            + e0[0] * t1[1] * t2[2] - e0[0] * t1[2] * t2[1]
                            - e0[1] * t0[0] * t1[2] + e0[1] * t0[0] * t2[2]
                            + e0[1] * t0[2] * t1[0] - e0[1] * t0[2] * t2[0]
                            - e0[1] * t1[0] * t2[2] + e0[1] * t1[2] * t2[0]
                            + e0[2] * t0[0] * t1[1] - e0[2] * t0[0] * t2[1]
                            - e0[2] * t0[1] * t1[0] + e0[2] * t0[1] * t2[0]
                            + e0[2] * t1[0] * t2[1] - e0[2] * t1[1] * t2[0]
                            - t0[0] * t1[1] * t2[2] + t0[0] * t1[2] * t2[1]
                            + t0[1] * t1[0] * t2[2] - t0[1] * t1[2] * t2[0]
                            - t0[2] * t1[0] * t2[1] + t0[2] * t1[1] * t2[0])
            / d;

        if (t < 0 || t > 1) {
            return false;
        }

        // u is the first barycentric coordinate for the triangle
        const Rational u = (-e0[0] * e1[1] * t0[2] + e0[0] * e1[1] * t2[2]
                            + e0[0] * e1[2] * t0[1] - e0[0] * e1[2] * t2[1]
                            - e0[0] * t0[1] * t2[2] + e0[0] * t0[2] * t2[1]
                            + e0[1] * e1[0] * t0[2] - e0[1] * e1[0] * t2[2]
                            - e0[1] * e1[2] * t0[0] + e0[1] * e1[2] * t2[0]
                            + e0[1] * t0[0] * t2[2] - e0[1] * t0[2] * t2[0]
                            - e0[2] * e1[0] * t0[1] + e0[2] * e1[0] * t2[1]
                            + e0[2] * e1[1] * t0[0] - e0[2] * e1[1] * t2[0]
                            - e0[2] * t0[0] * t2[1] + e0[2] * t0[1] * t2[0]
                            + e1[0] * t0[1] * t2[2] - e1[0] * t0[2] * t2[1]
                            - e1[1] * t0[0] * t2[2] + e1[1] * t0[2] * t2[0]
                            + e1[2] * t0[0] * t2[1] - e1[2] * t0[1] * t2[0])
            / d;

        // v is the second barycentric coordinate for the triangle
        const Rational v = (e0[0] * e1[1] * t0[2] - e0[0] * e1[1] * t1[2]
                            - e0[0] * e1[2] * t0[1] + e0[0] * e1[2] * t1[1]
                            + e0[0] * t0[1] * t1[2] - e0[0] * t0[2] * t1[1]
                            - e0[1] * e1[0] * t0[2] + e0[1] * e1[0] * t1[2]
                            + e0[1] * e1[2] * t0[0] - e0[1] * e1[2] * t1[0]
                            - e0[1] * t0[0] * t1[2] + e0[1] * t0[2] * t1[0]
                            + e0[2] * e1[0] * t0[1] - e0[2] * e1[0] * t1[1]
                            - e0[2] * e1[1] * t0[0] + e0[2] * e1[1] * t1[0]
                            + e0[2] * t0[0] * t1[1] - e0[2] * t0[1] * t1[0]
                            - e1[0] * t0[1] * t1[2] + e1[0] * t0[2] * t1[1]
                            + e1[1] * t0[0] * t1[2] - e1[1] * t0[2] * t1[0]
                            - e1[2] * t0[0] * t1[1] + e1[2] * t0[1] * t1[0])
            / d;

        const bool intersects =
            u >= 0 && u <= 1 && v >= 0 && v <= 1 && u + v <= 1;

        // Only write the outputs once the intersection is confirmed, so they
        // are never partially populated on a negative result.
        if (intersects) {
            _u = double(u);
            _v = double(v);
            _t = double(t);
        }

        return intersects;
    }
} // namespace
#endif

#ifndef IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION
namespace {
    // Solve [a b c] * (u, v, t) = rhs by Cramer's rule after the
    // predicates have certified a unique hit.
    Eigen::Vector3d edge_triangle_coordinates(
        Eigen::ConstRef<Eigen::Vector3d> e0,
        Eigen::ConstRef<Eigen::Vector3d> e1,
        Eigen::ConstRef<Eigen::Vector3d> t0,
        Eigen::ConstRef<Eigen::Vector3d> t1,
        Eigen::ConstRef<Eigen::Vector3d> t2)
    {
        const Eigen::Vector3d a = t1 - t0, b = t2 - t0;
        const Eigen::Vector3d c = e0 - e1, rhs = e0 - t0;
        const Eigen::Vector3d normal = a.cross(b);
        const double det = normal.dot(c);

        // Keep the double path only if every triple product in all four
        // determinants is bounded by 8 * |det|. This limits cancellation
        // in the ratios, without using a tolerance to classify the hit.
        const double scale = std::max(
            { a.lpNorm<Eigen::Infinity>(), b.lpNorm<Eigen::Infinity>(),
              c.lpNorm<Eigen::Infinity>(), rhs.lpNorm<Eigen::Infinity>() });
        if (std::abs(det) > scale * scale * scale / 8.0) {
            const Eigen::Vector3d side = c.cross(rhs);
            return Eigen::Vector3d(b.dot(side), -a.dot(side), normal.dot(rhs))
                / det;
        }

        // Even the initial subtractions may have lost the crossing
        // direction. Form the determinants from the original inputs.
        init_exact_arithmetic();
        const ExactVector3 origin = ExactVector3::from(t0.data(), 3);
        const ExactVector3 start = ExactVector3::from(e0.data(), 3);
        const ExactVector3 ea = ExactVector3::from(t1.data(), 3) - origin;
        const ExactVector3 eb = ExactVector3::from(t2.data(), 3) - origin;
        const ExactVector3 ec = start - ExactVector3::from(e1.data(), 3);
        const ExactVector3 erhs = start - origin;
        const ExactVector3 enormal = ea.cross(eb);
        const ExactVector3 eside = ec.cross(erhs);
        return Eigen::Vector3d(
                   eb.dot(eside).estimate(), -ea.dot(eside).estimate(),
                   enormal.dot(erhs).estimate())
            / enormal.dot(ec).estimate();
    }

    struct EdgeTriangleOrientations {
        bool intersects = false;
        bool is_degenerate = false;
        igl::Orientation ori1 = igl::Orientation::COPLANAR;
        igl::Orientation ori2 = igl::Orientation::COPLANAR;
        igl::Orientation s_u = igl::Orientation::COPLANAR;
        igl::Orientation s_v = igl::Orientation::COPLANAR;
        igl::Orientation s_w = igl::Orientation::COPLANAR;
    };

    /// @brief Exact orient3d edge-triangle intersection classification,
    ///        returning the triangle edge orientation signs.
    EdgeTriangleOrientations edge_triangle_intersection_orient3d(
        Eigen::ConstRef<Eigen::Vector3d> e0,
        Eigen::ConstRef<Eigen::Vector3d> e1,
        Eigen::ConstRef<Eigen::Vector3d> t0,
        Eigen::ConstRef<Eigen::Vector3d> t1,
        Eigen::ConstRef<Eigen::Vector3d> t2)
    {
        EdgeTriangleOrientations res;

        igl::predicates::exactinit();
        res.ori1 = igl::predicates::orient3d(t0, t1, t2, e0);
        res.ori2 = igl::predicates::orient3d(t0, t1, t2, e1);

        if (res.ori1 != igl::Orientation::COPLANAR
            && res.ori2 != igl::Orientation::COPLANAR && res.ori1 == res.ori2) {
            // Edge is strictly on one side of the triangle's plane.
            return res;
        }

        if (res.ori1 == igl::Orientation::COPLANAR
            && res.ori2 == igl::Orientation::COPLANAR) {
            // Test coplanar and degenerate configurations for overlap.
            // Leave the coordinates as NaN even for a single contact point.
            res.is_degenerate = true;
            res.intersects =
                coplanar_edge_triangle_intersection(e0, e1, t0, t1, t2);
            return res;
        }

        // Neither both COPLANAR nor the same nonzero sign, so the edge crosses
        // or touches the triangle's plane at a unique t in [0, 1] with nonzero
        // determinant d = orient3d(t0, t1, t2, e1) - orient3d(t0, t1, t2, e0).
        // The three predicates below give the exact signs of u*d, v*d, and
        // (1 - u - v)*d.
        const auto expected = (res.ori2 == igl::Orientation::POSITIVE
                               || res.ori1 == igl::Orientation::NEGATIVE)
            ? igl::Orientation::POSITIVE
            : igl::Orientation::NEGATIVE;

        res.s_u = igl::predicates::orient3d(e0, e1, t2, t0);
        if (res.s_u != igl::Orientation::COPLANAR && res.s_u != expected) {
            return res;
        }

        res.s_v = igl::predicates::orient3d(e0, e1, t0, t1);
        if (res.s_v != igl::Orientation::COPLANAR && res.s_v != expected) {
            return res;
        }

        res.s_w = igl::predicates::orient3d(e0, e1, t1, t2);
        res.intersects =
            res.s_w == igl::Orientation::COPLANAR || res.s_w == expected;
        return res;
    }
} // namespace
#endif

bool is_edge_intersecting_triangle(
    Eigen::ConstRef<Eigen::Vector3d> e0,
    Eigen::ConstRef<Eigen::Vector3d> e1,
    Eigen::ConstRef<Eigen::Vector3d> t0,
    Eigen::ConstRef<Eigen::Vector3d> t1,
    Eigen::ConstRef<Eigen::Vector3d> t2)
{
#ifdef IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION
    double u, v, t;
    return edge_triangle_intersection(e0, e1, t0, t1, t2, u, v, t);
#else
    return edge_triangle_intersection_orient3d(e0, e1, t0, t1, t2).intersects;
#endif
}

bool edge_triangle_intersection(
    Eigen::ConstRef<Eigen::Vector3d> e0,
    Eigen::ConstRef<Eigen::Vector3d> e1,
    Eigen::ConstRef<Eigen::Vector3d> t0,
    Eigen::ConstRef<Eigen::Vector3d> t1,
    Eigen::ConstRef<Eigen::Vector3d> t2,
    double& u,
    double& v,
    double& t)
{
    // Misses and all coplanar or degenerate cases leave the outputs as NaN.
    u = v = t = std::numeric_limits<double>::quiet_NaN();

#ifdef IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION
    // Robust plane-side gate: both edge endpoints strictly on one side of the
    // triangle's plane => no crossing.
    igl::predicates::exactinit();
    const auto ori1 = igl::predicates::orient3d(t0, t1, t2, e0);
    const auto ori2 = igl::predicates::orient3d(t0, t1, t2, e1);

    if (ori1 != igl::Orientation::COPLANAR && ori2 != igl::Orientation::COPLANAR
        && ori1 == ori2) {
        // edge is completely on one side of the plane that triangle is in
        return false;
    }

    if (ori1 == igl::Orientation::COPLANAR
        && ori2 == igl::Orientation::COPLANAR) {
        return coplanar_edge_triangle_intersection(e0, e1, t0, t1, t2);
    }

    return edge_intersecting_triangle_rational(e0, e1, t0, t1, t2, u, v, t);
#else
    const EdgeTriangleOrientations res =
        edge_triangle_intersection_orient3d(e0, e1, t0, t1, t2);
    if (!res.intersects) {
        return false;
    }

    if (res.is_degenerate) {
        return true;
    }

    const Eigen::Vector3d uvt = edge_triangle_coordinates(e0, e1, t0, t1, t2);

    // Snap exact boundary predicates and clamp floating-point roundoff to the
    // valid simplex domain since intersection has already been certified.
    if (res.s_u == igl::Orientation::COPLANAR
        && res.s_v == igl::Orientation::COPLANAR) {
        u = 0.0;
        v = 0.0;
    } else if (
        res.s_v == igl::Orientation::COPLANAR
        && res.s_w == igl::Orientation::COPLANAR) {
        u = 1.0;
        v = 0.0;
    } else if (
        res.s_u == igl::Orientation::COPLANAR
        && res.s_w == igl::Orientation::COPLANAR) {
        u = 0.0;
        v = 1.0;
    } else {
        u = (res.s_u == igl::Orientation::COPLANAR)
            ? 0.0
            : std::clamp(uvt[0], 0.0, 1.0);
        v = (res.s_v == igl::Orientation::COPLANAR)
            ? 0.0
            : std::clamp(uvt[1], 0.0, 1.0);
        if (res.s_w == igl::Orientation::COPLANAR || u + v > 1.0) {
            const double sum = u + v;
            if (sum > 0.0) {
                if (u <= v) {
                    u /= sum;
                    v = 1.0 - u;
                } else {
                    v /= sum;
                    u = 1.0 - v;
                }
            }
        }
    }

    if (res.ori1 == igl::Orientation::COPLANAR) {
        t = 0.0;
    } else if (res.ori2 == igl::Orientation::COPLANAR) {
        t = 1.0;
    } else {
        t = std::clamp(uvt[2], 0.0, 1.0);
    }

    return true;
#endif
}

} // namespace ipc
