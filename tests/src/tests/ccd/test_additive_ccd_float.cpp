#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <ipc/ccd/additive_ccd.hpp>

#include <array>
#include <cstdint>
#include <random>

using namespace ipc;

namespace {

using Points = std::array<Eigen::Vector3d, 8>;

// The query kinds, with the positions each one reads: the first four are at
// t = 0 and the last four at t = 1.
enum class Kind : std::uint8_t {
    POINT_POINT,
    POINT_EDGE,
    POINT_TRIANGLE,
    EDGE_EDGE
};

template <typename Compute>
bool query(
    const Kind kind,
    const Points& q,
    const Eigen::Vector3d& offset,
    double& toi,
    const double min_distance)
{
    Points p = q;
    for (auto& v : p) {
        v += offset;
    }
    constexpr double RESCALING = AdditiveCCD::DEFAULT_CONSERVATIVE_RESCALING;
    constexpr long ITERATIONS = AdditiveCCD::UNLIMITTED_ITERATIONS;
    switch (kind) {
    case Kind::POINT_POINT:
        return additive_point_point_ccd<Compute>(
            p[0], p[1], p[4], p[5], toi, min_distance, 1.0, RESCALING,
            ITERATIONS);
    case Kind::POINT_EDGE:
        return additive_point_edge_ccd<Compute>(
            p[0], p[1], p[2], p[4], p[5], p[6], toi, min_distance, 1.0,
            RESCALING, ITERATIONS);
    case Kind::POINT_TRIANGLE:
        return additive_point_triangle_ccd<Compute>(
            p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], toi, min_distance,
            1.0, RESCALING, ITERATIONS);
    default:
        return additive_edge_edge_ccd<Compute>(
            p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], toi, min_distance,
            1.0, RESCALING, ITERATIONS);
    }
}

} // namespace

TEST_CASE(
    "Float additive CCD from double positions does not depend on where the "
    "query is",
    "[ccd][additive][float]")
{
    const Kind kind = GENERATE(
        Kind::POINT_POINT, Kind::POINT_EDGE, Kind::POINT_TRIANGLE,
        Kind::EDGE_EDGE);

    // Primitives of size ~1 moving by up to their own size, so many collide.
    // Float resolves only ~0.03 at 3e5, which changes the outcome of a query
    // this close to contact if the positions are cast without a shift.
    std::mt19937 gen(321);
    std::uniform_real_distribution<double> u(-1, 1);
    const auto random_point = [&]() {
        return Eigen::Vector3d(u(gen), u(gen), u(gen));
    };
    const Eigen::Vector3d far(1e5, -2e5, 3e5);
    constexpr double SEPARATION = 0.3;

    int hits = 0;
    for (int i = 0; i < 2000; ++i) {
        Points q;
        for (int k = 0; k < 4; ++k) {
            q[k] = random_point();
            q[4 + k] = q[k] + random_point();
        }
        CAPTURE(i);

        double toi_double = 0, toi_near = 0, toi_far = 0;
        const bool hit_double = query<void>(
            kind, q, Eigen::Vector3d::Zero(), toi_double, SEPARATION);
        const bool hit_near = query<float>(
            kind, q, Eigen::Vector3d::Zero(), toi_near, SEPARATION);
        const bool hit_far = query<float>(kind, q, far, toi_far, SEPARATION);

        CHECK(hit_far == hit_near);
        CHECK(hit_near == hit_double);
        if (hit_double) {
            ++hits;
            CHECK(toi_far == Catch::Approx(toi_near).margin(1e-4));
            CHECK(toi_near == Catch::Approx(toi_double).margin(1e-2));
        }
    }
    // Both outcomes occur.
    CHECK(hits > 20);
    CHECK(hits < 1900);
}

TEST_CASE(
    "Edges that float treats as parallel and double does not are flagged",
    "[ccd][additive][float]")
{
    // Two almost collinear cloth edges, 2e-6 apart. The sine of their angle is
    // ~2e-4, which float treats as parallel and double does not, so float
    // misjudged the distance between them and moved this query's time of impact
    // by 0.096.
    Points p = { {
        { 0.03579460084438324, -0.042028501629829407, -0.60087102651596069 },
        { 0.039753898978233337, -0.037842601537704468, -0.60215699672698975 },
        { 0.03579220175743103, -0.042028501629829407, -0.6008790135383606 },
        { 0.039751298725605011, -0.037842601537704468, -0.60216599702835083 },
        { 0.035866100341081619, -0.042115800082683563, -0.603954017162323 },
        { 0.039833400398492813, -0.037921298295259476, -0.605243980884552 },
        { 0.035869501531124115, -0.042115800082683563, -0.60394400358200073 },
        { 0.039837099611759186, -0.037921298295259476, -0.60523200035095215 },
    } };
    const auto flagged = [](const Points& q) {
        const Eigen::Vector3d points[8] = { q[0], q[1], q[2], q[3],
                                            q[4], q[5], q[6], q[7] };
        return detail::edges_misclassified_as_parallel<float>(points);
    };
    CHECK(flagged(p));

    // Exactly parallel edges are parallel in both precisions.
    p[2] = p[0] + Eigen::Vector3d(0, 0, 1e-3);
    p[3] = p[1] + Eigen::Vector3d(0, 0, 1e-3);
    p[6] = p[4] + Eigen::Vector3d(0, 0, 1e-3);
    p[7] = p[5] + Eigen::Vector3d(0, 0, 1e-3);
    CHECK_FALSE(flagged(p));

    // Clearly crossing edges are not parallel in either.
    p[3] = p[2] + Eigen::Vector3d(0, 0.04, 0);
    p[7] = p[6] + Eigen::Vector3d(0, 0.04, 0);
    CHECK_FALSE(flagged(p));
}

TEST_CASE(
    "Points are shifted only when they are narrowed", "[ccd][additive][float]")
{
    const Eigen::Vector3d doubles[3] = { { 100.25, 50.5, -20.125 },
                                         { 101.5, 49.75, -19.5 },
                                         { 99.75, 51.25, -21.0 } };
    const Eigen::Vector3f floats[3] = { doubles[0].cast<float>(),
                                        doubles[1].cast<float>(),
                                        doubles[2].cast<float>() };

    // Narrowing shifts them to their mean, far below their ~100 magnitude.
    Eigen::Vector3f narrowed[3];
    detail::shift_and_cast(doubles, narrowed);
    CHECK((narrowed[0] + narrowed[1] + narrowed[2]).norm() < 1e-4);

    // Staying in double, and widening, leave them as they are.
    Eigen::Vector3d same[3], widened[3];
    detail::shift_and_cast(doubles, same);
    detail::shift_and_cast(floats, widened);
    for (int k = 0; k < 3; ++k) {
        CHECK(same[k] == doubles[k]);
        CHECK(widened[k] == floats[k].cast<double>());
    }
}
