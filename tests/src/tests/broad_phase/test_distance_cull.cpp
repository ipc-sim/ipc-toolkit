#include <ipc/broad_phase/details/distance_cull.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <Eigen/Geometry>

#include <array>
#include <cmath>
#include <random>

using namespace ipc;

namespace {

/// Check that culled_by_distance agrees with the double-precision decision
/// for one primitive pair under many random rigid motions and separations.
///
/// The float screen only exists to skip double arithmetic, so its answer must
/// always equal (distance² >= threshold²) in double. A screen whose error
/// bound is too small for the pair's conditioning culls pairs that are
/// actually inside the threshold, i.e., it drops contacts.
///
/// @param make_pair Builds the pair's NA + NB vertices (first primitive first)
///                  at separation d, in a canonical frame.
template <int NA, int NB, typename MakePair>
void check_matches_double(const MakePair& make_pair, const double threshold)
{
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> uniform(-1, 1);

    int a[NA], b[NB];
    for (int i = 0; i < NA; i++) {
        a[i] = i;
    }
    for (int j = 0; j < NB; j++) {
        b[j] = NA + j;
    }

    // Both sides of the threshold, from within rounding noise to far away.
    constexpr std::array<double, 7> SEPARATIONS = { {
        0.5,
        1 - 1e-4,
        1 - 1e-6,
        1 + 1e-6,
        1 + 1e-4,
        2,
        10,
    } };

    int mismatches = 0;
    double first_mismatch_d = -1;
    for (int trial = 0; trial < 2000; trial++) {
        const double d = threshold * SEPARATIONS[trial % SEPARATIONS.size()];
        const Eigen::Matrix3d R =
            Eigen::Quaterniond(
                uniform(rng), uniform(rng), uniform(rng), uniform(rng))
                .normalized()
                .toRotationMatrix();
        // Far from the origin, so a screen that is not pair-local fails too.
        const Eigen::Vector3d T(
            1e3 * uniform(rng), 1e3 * uniform(rng), 1e3 * uniform(rng));

        std::array<Eigen::Vector3d, NA + NB> P = make_pair(d, rng);
        for (auto& p : P) {
            p = R * p + T;
        }
        const auto point = [&](const int k) -> const Eigen::Vector3d& {
            return P[k];
        };

        const double threshold_sq = threshold * threshold;
        const bool expected =
            details::primitive_distance_sq<NA, NB>(a, b, point) >= threshold_sq;
        if (details::culled_by_distance<NA, NB>(a, b, point, threshold_sq)
            != expected) {
            if (mismatches++ == 0) {
                first_mismatch_d = d / threshold;
            }
        }
    }
    CAPTURE(threshold, first_mismatch_d);
    CHECK(mismatches == 0);
}

} // namespace

TEST_CASE(
    "Distance cull agrees with double precision for well-separated points",
    "[broad_phase][distance_filter]")
{
    const double threshold = GENERATE(1e-2, 1e-4, 1e-6);
    check_matches_double<1, 1>(
        [](const double d, auto&) {
            return std::array<Eigen::Vector3d, 2> { {
                Eigen::Vector3d::Zero(),
                Eigen::Vector3d(d, 0, 0),
            } };
        },
        threshold);
}

TEST_CASE(
    "Distance cull agrees with double precision near short edges",
    "[broad_phase][distance_filter]")
{
    // The edge's length relative to the threshold: a point-line distance
    // divides by it, so short edges amplify the float rounding error.
    const double edge_length = GENERATE(1.0, 1e-1, 5e-2, 1e-2, 1e-3, 1e-4);
    CAPTURE(edge_length);
    check_matches_double<2, 1>(
        [edge_length](const double d, std::mt19937_64& rng) {
            std::uniform_real_distribution<double> x(
                0.2 * edge_length, 0.8 * edge_length);
            return std::array<Eigen::Vector3d, 3> { {
                Eigen::Vector3d::Zero(),
                Eigen::Vector3d(edge_length, 0, 0),
                Eigen::Vector3d(x(rng), d, 0),
            } };
        },
        /*threshold=*/1.0);
}

TEST_CASE(
    "Distance cull agrees with double precision for nearly parallel edges",
    "[broad_phase][distance_filter]")
{
    // Two unit edges crossing over their midpoints at angle theta and
    // separated by d along their common normal, so the closest points are
    // interior to both edges.
    const double sin_theta =
        GENERATE(1.0, 1e-1, 1e-2, 3e-3, 1.5e-3, 1.05e-3, 5e-4);
    const double threshold = GENERATE(1e-2, 1e-4, 1e-6);
    CAPTURE(sin_theta);
    const double cos_theta = std::sqrt(1 - sin_theta * sin_theta);
    check_matches_double<2, 2>(
        [&](const double d, auto&) {
            return std::array<Eigen::Vector3d, 4> { {
                Eigen::Vector3d(-0.5, 0, 0),
                Eigen::Vector3d(0.5, 0, 0),
                Eigen::Vector3d(-0.5 * cos_theta, -0.5 * sin_theta, d),
                Eigen::Vector3d(0.5 * cos_theta, 0.5 * sin_theta, d),
            } };
        },
        threshold);
}

TEST_CASE(
    "Distance cull agrees with double precision for a short edge crossing a "
    "long one",
    "[broad_phase][distance_filter]")
{
    const double edge_length = GENERATE(1e-1, 1e-2, 1e-3, 1e-4);
    CAPTURE(edge_length);
    check_matches_double<2, 2>(
        [edge_length](const double d, auto&) {
            return std::array<Eigen::Vector3d, 4> { {
                Eigen::Vector3d(-0.5 * edge_length, 0, 0),
                Eigen::Vector3d(0.5 * edge_length, 0, 0),
                Eigen::Vector3d(0, -0.5, d),
                Eigen::Vector3d(0, 0.5, d),
            } };
        },
        /*threshold=*/1.0);
}

TEST_CASE(
    "Distance cull agrees with double precision near sliver triangles",
    "[broad_phase][distance_filter]")
{
    // The triangle's height over its base. The point-plane distance divides
    // by the triangle's normal, whose float cross product cancels for slivers.
    const double aspect = GENERATE(1.0, 1e-1, 3e-2, 1e-2, 1e-3, 1e-4);
    const double threshold = GENERATE(1e-2, 1e-4, 1e-6);
    // Above the triangle's interior, or beside its long edge in its plane.
    const bool above = GENERATE(true, false);
    CAPTURE(aspect, above);
    check_matches_double<1, 3>(
        [&](const double d, std::mt19937_64& rng) {
            std::uniform_real_distribution<double> x(0.2, 0.8);
            const Eigen::Vector3d p = above
                ? Eigen::Vector3d(x(rng), aspect / 3, d)
                : Eigen::Vector3d(x(rng), -d, 0);
            return std::array<Eigen::Vector3d, 4> { {
                p,
                Eigen::Vector3d(0, 0, 0),
                Eigen::Vector3d(1, 0, 0),
                Eigen::Vector3d(0.5, aspect, 0),
            } };
        },
        threshold);
}
