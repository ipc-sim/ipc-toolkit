#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <ipc/geometry/intersection.hpp>

#include <cmath>
#include <utility>

using namespace ipc;

TEST_CASE("edge_triangle_intersection barycentric", "[intersections]")
{
    const Eigen::Vector3d t0(-1, -1, 0), t1(1, -1, 0), t2(0, 1, 0);

    SECTION("vertical edge through the interior")
    {
        double u, v, t;
        const bool hit = edge_triangle_intersection(
            Eigen::Vector3d(0, -0.2, -1), Eigen::Vector3d(0, -0.2, 1), t0, t1,
            t2, u, v, t);
        CHECK(hit);
        CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-9));
        CHECK(u >= 0.0);
        CHECK(v >= 0.0);
        CHECK(u + v <= 1.0 + 1e-9);
    }

    SECTION("recovered point matches the barycentric coordinates")
    {
        const Eigen::Vector3d e0(0.1, -0.3, -2), e1(0.1, -0.3, 1);

        double u, v, t;
        REQUIRE(edge_triangle_intersection(e0, e1, t0, t1, t2, u, v, t));

        // The two parameterizations of the hit point must agree.
        const Eigen::Vector3d p_tri = t0 + u * (t1 - t0) + v * (t2 - t0);
        const Eigen::Vector3d p_edge = e0 + t * (e1 - e0);
        CHECK((p_tri - p_edge).norm() < 1e-12);
        CHECK_THAT(p_edge.z(), Catch::Matchers::WithinAbs(0.0, 1e-12));
    }

    SECTION("edge entirely above the plane misses")
    {
        double u, v, t;
        CHECK(!edge_triangle_intersection(
            Eigen::Vector3d(0, 0, 0.5), Eigen::Vector3d(0, 0, 1.5), t0, t1, t2,
            u, v, t));
        // Outputs are NaN, not indeterminate, on a miss.
        CHECK(std::isnan(u));
        CHECK(std::isnan(v));
        CHECK(std::isnan(t));
    }

    SECTION("edge crosses the plane outside the triangle")
    {
        double u, v, t;
        CHECK(!edge_triangle_intersection(
            Eigen::Vector3d(5, 5, -1), Eigen::Vector3d(5, 5, 1), t0, t1, t2, u,
            v, t));
        CHECK(std::isnan(u));
        CHECK(std::isnan(v));
        CHECK(std::isnan(t));
    }

    SECTION("agrees with is_edge_intersecting_triangle")
    {
        const Eigen::Vector3d e0(0, -0.2, -1), e1(0, -0.2, 1);
        double u, v, t;
        CHECK(
            edge_triangle_intersection(e0, e1, t0, t1, t2, u, v, t)
            == is_edge_intersecting_triangle(e0, e1, t0, t1, t2));
    }

    SECTION("coplanar edges report exact overlap with NaN coordinates")
    {
        const Eigen::Vector3d ct0(-3, 1, 0), ct1(1, 3, 0), ct2(-2, -2, 0);
        const Eigen::Vector3d ce0(2, 2, 0), ce1(-1, 0, 0);

        for (const auto& [a, b] :
             { std::pair { ce0, ce1 }, std::pair { ce1, ce0 } }) {
            double u, v, t;
            CHECK(edge_triangle_intersection(a, b, ct0, ct1, ct2, u, v, t));
            CHECK(std::isnan(u));
            CHECK(std::isnan(v));
            CHECK(std::isnan(t));
            CHECK(is_edge_intersecting_triangle(a, b, ct0, ct1, ct2));
        }

        // Disjoint coplanar edges must return false (e.g. non-adjacent
        // triangles on a flat triangulated mesh face).
        const Eigen::Vector3d de0(0.0, 0.8453205, 0.15467948);
        const Eigen::Vector3d de1(0.0, 0.7083333, 0.29166666);
        const Eigen::Vector3d dt0(0.0, 0.5, 0.22023809);
        const Eigen::Vector3d dt1(0.0, 0.75, 0.0);
        const Eigen::Vector3d dt2(0.0, 0.5, 0.0);
        for (const auto& [a, b] :
             { std::pair { de0, de1 }, std::pair { de1, de0 } }) {
            double u, v, t;
            CHECK(!edge_triangle_intersection(a, b, dt0, dt1, dt2, u, v, t));
            CHECK(std::isnan(u));
            CHECK(std::isnan(v));
            CHECK(std::isnan(t));
            CHECK(!is_edge_intersecting_triangle(a, b, dt0, dt1, dt2));
        }

        // Overlapping coplanar triangles: all 6 directed edges in both orders.
        const Eigen::Vector3d tri_a[3] = {
            Eigen::Vector3d(-2, -1, 0),
            Eigen::Vector3d(2, -1, 0),
            Eigen::Vector3d(0, 2, 0),
        };
        const Eigen::Vector3d tri_b[3] = {
            Eigen::Vector3d(-2, 1, 0),
            Eigen::Vector3d(2, 1, 0),
            Eigen::Vector3d(0, -2, 0),
        };
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3;
            for (const auto& [a, b] : { std::pair { tri_a[i], tri_a[j] },
                                        std::pair { tri_a[j], tri_a[i] } }) {
                double u, v, t;
                CHECK(edge_triangle_intersection(
                    a, b, tri_b[0], tri_b[1], tri_b[2], u, v, t));
                CHECK(std::isnan(u));
                CHECK(std::isnan(v));
                CHECK(std::isnan(t));
                CHECK(is_edge_intersecting_triangle(
                    a, b, tri_b[0], tri_b[1], tri_b[2]));
            }
            for (const auto& [a, b] : { std::pair { tri_b[i], tri_b[j] },
                                        std::pair { tri_b[j], tri_b[i] } }) {
                double u, v, t;
                CHECK(edge_triangle_intersection(
                    a, b, tri_a[0], tri_a[1], tri_a[2], u, v, t));
                CHECK(std::isnan(u));
                CHECK(std::isnan(v));
                CHECK(std::isnan(t));
                CHECK(is_edge_intersecting_triangle(
                    a, b, tri_a[0], tri_a[1], tri_a[2]));
            }
        }
    }

    SECTION("degenerate triangle reports exact overlap with NaN coordinates")
    {
        const Eigen::Vector3d dt0(0, 0, 0), dt1(1, 0, 0), dt2(2, 0, 0);
        double u, v, t;
        CHECK(edge_triangle_intersection(
            Eigen::Vector3d(1, -1, 0), Eigen::Vector3d(1, 1, 0), dt0, dt1, dt2,
            u, v, t));
        CHECK(std::isnan(u));
        CHECK(std::isnan(v));
        CHECK(std::isnan(t));
        CHECK(is_edge_intersecting_triangle(
            Eigen::Vector3d(1, -1, 0), Eigen::Vector3d(1, 1, 0), dt0, dt1,
            dt2));

        // Skew edge misses the collinear degenerate triangle.
        CHECK(!edge_triangle_intersection(
            Eigen::Vector3d(1, -1, 1), Eigen::Vector3d(1, 1, 1), dt0, dt1, dt2,
            u, v, t));
        CHECK(!is_edge_intersecting_triangle(
            Eigen::Vector3d(1, -1, 1), Eigen::Vector3d(1, 1, 1), dt0, dt1,
            dt2));
        CHECK(std::isnan(u));
        CHECK(std::isnan(v));
        CHECK(std::isnan(t));

        // Disjoint coplanar edge misses the collinear degenerate triangle.
        CHECK(!edge_triangle_intersection(
            Eigen::Vector3d(3, -1, 0), Eigen::Vector3d(3, 1, 0), dt0, dt1, dt2,
            u, v, t));
        CHECK(!is_edge_intersecting_triangle(
            Eigen::Vector3d(3, -1, 0), Eigen::Vector3d(3, 1, 0), dt0, dt1,
            dt2));
        CHECK(std::isnan(u));
        CHECK(std::isnan(v));
        CHECK(std::isnan(t));
    }

    SECTION("transverse boundary hit is symmetric in endpoint order")
    {
        const Eigen::Vector3d bt0(0, 0, 0), bt1(2, 0, 0), bt2(-3, -3, -3);
        const Eigen::Vector3d be0(-2, -3, 1), be1(4, 3, -1);

        for (const double scale : { 1.0, 1000.0 }) {
            const Eigen::Vector3d st0 = scale * bt0;
            const Eigen::Vector3d st1 = scale * bt1;
            const Eigen::Vector3d st2 = scale * bt2;
            const Eigen::Vector3d se0 = scale * be0;
            const Eigen::Vector3d se1 = scale * be1;

            for (const auto& [a, b] :
                 { std::pair { se0, se1 }, std::pair { se1, se0 } }) {
                double u, v, t;
                REQUIRE(
                    edge_triangle_intersection(a, b, st0, st1, st2, u, v, t));
                CHECK(is_edge_intersecting_triangle(a, b, st0, st1, st2));
                CHECK_THAT(u, Catch::Matchers::WithinAbs(0.5, 1e-12));
                CHECK(v == 0.0);
                CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-12));
                const Eigen::Vector3d p_tri =
                    st0 + u * (st1 - st0) + v * (st2 - st0);
                const Eigen::Vector3d p_edge = a + t * (b - a);
                CHECK((p_tri - p_edge).norm() < 1e-9 * scale);
                CHECK(
                    (p_tri - Eigen::Vector3d(scale, 0, 0)).norm()
                    < 1e-9 * scale);
            }
        }
    }

    SECTION("nearly coplanar crossing retains its hit location")
    {
        // In binary64 the offsets z - x - y are 2^-55 and -2^-54.
        // Subtracting the endpoints in double loses the crossing direction.
        const Eigen::Vector3d a(0.3, -0.1, 0.2), b(1.1, 0.2, 1.3);
        const Eigen::Vector3d p(0, 0, 0), q(2, 0, 2), r(0, 2, 2);

        for (const bool reverse : { false, true }) {
            CAPTURE(reverse);
            const auto& e0 = reverse ? b : a;
            const auto& e1 = reverse ? a : b;
            double u, v, t;
            REQUIRE(edge_triangle_intersection(e0, e1, p, q, r, u, v, t));
            CHECK(is_edge_intersecting_triangle(e0, e1, p, q, r));
            CHECK_THAT(u, Catch::Matchers::WithinAbs(17.0 / 60.0, 1e-14));
            CHECK(v == 0.0);
            CHECK_THAT(
                t,
                Catch::Matchers::WithinAbs(
                    reverse ? 2.0 / 3.0 : 1.0 / 3.0, 1e-14));
            const Eigen::Vector3d p_tri = p + u * (q - p) + v * (r - p);
            const Eigen::Vector3d p_edge = e0 + t * (e1 - e0);
            CHECK((p_tri - p_edge).norm() < 1e-14);
        }
    }

    SECTION("vertex, edge, and endpoint-on-plane hits")
    {
        double u, v, t;

        // Hit right at vertex t0.
        REQUIRE(edge_triangle_intersection(
            Eigen::Vector3d(-1, -1, -1), Eigen::Vector3d(-1, -1, 1), t0, t1, t2,
            u, v, t));
        CHECK(u == 0.0);
        CHECK(v == 0.0);
        CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-12));

        // Hit right at vertex t1.
        REQUIRE(edge_triangle_intersection(
            Eigen::Vector3d(1, -1, -1), Eigen::Vector3d(1, -1, 1), t0, t1, t2,
            u, v, t));
        CHECK(u == 1.0);
        CHECK(v == 0.0);
        CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-12));

        // Hit right at vertex t2.
        REQUIRE(edge_triangle_intersection(
            Eigen::Vector3d(0, 1, -1), Eigen::Vector3d(0, 1, 1), t0, t1, t2, u,
            v, t));
        CHECK(u == 0.0);
        CHECK(v == 1.0);
        CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-12));

        // Hit on edge t0-t2 (u == 0).
        REQUIRE(edge_triangle_intersection(
            Eigen::Vector3d(-0.5, 0.0, -1), Eigen::Vector3d(-0.5, 0.0, 1), t0,
            t1, t2, u, v, t));
        CHECK(u == 0.0);
        CHECK_THAT(v, Catch::Matchers::WithinAbs(0.5, 1e-12));
        CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-12));

        // Hit on edge t1-t2 (u + v == 1, exercises s_w == COPLANAR
        // normalization with exact non-power-of-two barycentrics u=2/3, v=1/3).
        const Eigen::Vector3d nt0(0, 0, 0), nt1(3, 0, 0), nt2(0, 3, 0);
        const Eigen::Vector3d p_t12(2, 1, 0);
        REQUIRE(edge_triangle_intersection(
            p_t12 + Eigen::Vector3d(1, -2, -1),
            p_t12 + Eigen::Vector3d(-1, 2, 1), nt0, nt1, nt2, u, v, t));
        CHECK(u > 0.0);
        CHECK(v > 0.0);
        CHECK(u + v <= 1.0);
        CHECK_THAT(u + v, Catch::Matchers::WithinAbs(1.0, 1e-12));
        CHECK_THAT(u, Catch::Matchers::WithinAbs(2.0 / 3.0, 1e-12));
        CHECK_THAT(v, Catch::Matchers::WithinAbs(1.0 / 3.0, 1e-12));
        CHECK_THAT(t, Catch::Matchers::WithinAbs(0.5, 1e-12));

        // Edge starts on the triangle plane inside the triangle (t = 0).
        REQUIRE(edge_triangle_intersection(
            Eigen::Vector3d(0, 0, 0), Eigen::Vector3d(0, 0, 1), t0, t1, t2, u,
            v, t));
        CHECK(t == 0.0);
        CHECK(u >= 0.0);
        CHECK(v >= 0.0);
        CHECK(u + v <= 1.0);

        // Edge ends on the triangle plane inside the triangle (t = 1).
        REQUIRE(edge_triangle_intersection(
            Eigen::Vector3d(0, 0, 1), Eigen::Vector3d(0, 0, 0), t0, t1, t2, u,
            v, t));
        CHECK(t == 1.0);
        CHECK(u >= 0.0);
        CHECK(v >= 0.0);
        CHECK(u + v <= 1.0);

        // Edge touches the plane outside the triangle -> miss.
        CHECK(!edge_triangle_intersection(
            Eigen::Vector3d(5, 5, 0), Eigen::Vector3d(5, 5, 1), t0, t1, t2, u,
            v, t));
        CHECK(!is_edge_intersecting_triangle(
            Eigen::Vector3d(5, 5, 0), Eigen::Vector3d(5, 5, 1), t0, t1, t2));
        CHECK(std::isnan(u));
        CHECK(std::isnan(v));
        CHECK(std::isnan(t));
    }
}
