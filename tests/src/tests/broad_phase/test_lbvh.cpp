#include <ipc/candidates/candidate_vector.hpp>
#include <ipc/config.hpp>

#include <tests/config.hpp>
#include <tests/utils.hpp>

#include <tests/broad_phase/lbvh_validation.hpp>

#include <ipc/broad_phase/brute_force.hpp>
#include <ipc/broad_phase/spatial_hash.hpp>
#include <ipc/broad_phase/lbvh.hpp>
#include <ipc/candidates/candidates.hpp>
#include <ipc/collisions/normal/normal_collisions.hpp>
#include <ipc/distance/edge_edge.hpp>
#include <ipc/distance/point_edge.hpp>
#include <ipc/distance/point_point.hpp>
#include <ipc/distance/point_triangle.hpp>
#include <ipc/utils/profiler.hpp>

#include <igl/edges.h>

#include <tbb/parallel_sort.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark.hpp>

using namespace ipc;
using ipc::tests::check_valid_lbvh_nodes;

TEST_CASE("LBVH::build", "[broad_phase][lbvh]")
{
    constexpr double inflation_radius = 1e-3;

    const std::shared_ptr<LBVH> lbvh = std::make_shared<LBVH>();

    SECTION("Static")
    {
        const std::string mesh = GENERATE("cube.ply", "bunny.ply");

        Eigen::MatrixXd vertices;
        Eigen::MatrixXi edges, faces;
        REQUIRE(tests::load_mesh(mesh, vertices, edges, faces));

        lbvh->build(vertices, edges, faces, inflation_radius);
    }
    SECTION("Dynamic")
    {
        const std::string mesh_t0 = "cloth_ball92.ply";
        const std::string mesh_t1 = "cloth_ball93.ply";

        Eigen::MatrixXd vertices_t0, vertices_t1;
        Eigen::MatrixXi edges, faces;
        REQUIRE(tests::load_mesh(mesh_t0, vertices_t0, edges, faces));
        REQUIRE(tests::load_mesh(mesh_t1, vertices_t1, edges, faces));

        lbvh->build(vertices_t0, vertices_t1, edges, faces, inflation_radius);
    }

    // -- TODO: Check the morton codes ----------------------------------------
    // -- TODO: Check the morton codes are sorted -----------------------------

    // -- Check the LBVH nodes are all reachable and contain their children ---

    check_valid_lbvh_nodes(lbvh->vertex_nodes());
    check_valid_lbvh_nodes(lbvh->edge_nodes());
    check_valid_lbvh_nodes(lbvh->face_nodes());

    // -- Check clear() works -------------------------------------------------
    lbvh->clear();

    // CHECK(lbvh->vertex_boxes().empty());
    // CHECK(lbvh->edge_boxes().empty());
    // CHECK(lbvh->face_boxes().empty());

    CHECK(lbvh->vertex_nodes().empty());
    CHECK(lbvh->edge_nodes().empty());
    CHECK(lbvh->face_nodes().empty());
}

namespace {

/// @brief Checks if every candidate in the expected vector is present in the actual vector.
/// @tparam Candidate The type of the candidate (e.g., VertexVertexCandidate, EdgeEdgeCandidate).
/// @param actual The vector of candidates found by the algorithm.
/// @param expected The vector of candidates that are expected to be found.
/// @return true If all candidates in `expected` are found in `actual`.
/// @return false Otherwise.
template <typename Candidate>
bool contains_all_candidates(
    ipc::CandidateVector<Candidate> actual,
    ipc::CandidateVector<Candidate> expected)
{
    // 1. Sort the actual candidates to prepare for set operations
    tbb::parallel_sort(actual.begin(), actual.end());
    // Ensure 'actual' has no duplicates to treat it as a mathematical set
    REQUIRE(std::unique(actual.begin(), actual.end()) == actual.end());

    // 2. Sort the expected candidates
    tbb::parallel_sort(expected.begin(), expected.end());
    // Ensure 'expected' has no duplicates to treat it as a mathematical set
    REQUIRE(std::unique(expected.begin(), expected.end()) == expected.end());

    // 3. Check if 'expected' is a subset of 'actual'
    // std::includes requires both ranges to be sorted.
    // It returns true if every element in the second range is found in the
    // first range.
    return std::includes(
        actual.begin(), actual.end(), expected.begin(), expected.end());
}

} // namespace

TEST_CASE("LBVH::detect_*_candidates", "[broad_phase][lbvh]")
{
    constexpr double inflation_radius = 0;

    std::string mesh_t0, mesh_t1;
    SECTION("Two cubes")
    {
        mesh_t0 = "two-cubes-far.ply";
        mesh_t1 = "two-cubes-intersecting.ply";
    }
    SECTION("Cloth-Ball")
    {
        mesh_t0 = "cloth_ball92.ply";
        mesh_t1 = "cloth_ball93.ply";
    }
    if (!tests::use_small_test_inputs()) {
        SECTION("Armadillo-Rollers")
        {
            mesh_t0 = "armadillo-rollers/326.ply";
            mesh_t1 = "armadillo-rollers/327.ply";
        }
        SECTION("Cloth-Funnel")
        {
            mesh_t0 = "cloth-funnel/227.ply";
            mesh_t1 = "cloth-funnel/228.ply";
        }
        SECTION("N-Body-Simulation")
        {
            mesh_t0 = "n-body-simulation/balls16_18.ply";
            mesh_t1 = "n-body-simulation/balls16_19.ply";
        }
        SECTION("Rod-Twist")
        {
            mesh_t0 = "rod-twist/3036.ply";
            mesh_t1 = "rod-twist/3037.ply";
        }
    }
    // SECTION("Puffer-Ball")
    // {
    //     mesh_t0 = "puffer-ball/20.ply";
    //     mesh_t1 = "puffer-ball/21.ply";
    // }

    Eigen::MatrixXd vertices_t0, vertices_t1;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(mesh_t0, vertices_t0, edges, faces));
    REQUIRE(tests::load_mesh(mesh_t1, vertices_t1, edges, faces));

    const std::shared_ptr<LBVH> lbvh = std::make_shared<LBVH>();
    lbvh->build(vertices_t0, vertices_t1, edges, faces, inflation_radius);

    const std::shared_ptr<SpatialHash> spatial_hash =
        std::make_shared<SpatialHash>();
    spatial_hash->build(
        vertices_t0, vertices_t1, edges, faces, inflation_radius);

    // detect_vertex_vertex_candidates
    {
        ipc::CandidateVector<VertexVertexCandidate> vv_candidates;
        lbvh->detect_vertex_vertex_candidates(vv_candidates);

        ipc::CandidateVector<VertexVertexCandidate> expected_vv_candidates;
        spatial_hash->detect_vertex_vertex_candidates(expected_vv_candidates);

        CHECK(vv_candidates.size() >= expected_vv_candidates.size());
        CHECK(contains_all_candidates(vv_candidates, expected_vv_candidates));
    }

    {
        ipc::CandidateVector<EdgeVertexCandidate> ev_candidates;
        lbvh->detect_edge_vertex_candidates(ev_candidates);

        ipc::CandidateVector<EdgeVertexCandidate> expected_ev_candidates;
        spatial_hash->detect_edge_vertex_candidates(expected_ev_candidates);

        CHECK(ev_candidates.size() >= expected_ev_candidates.size());
        CHECK(contains_all_candidates(ev_candidates, expected_ev_candidates));
    }

    {
        ipc::CandidateVector<EdgeEdgeCandidate> ee_candidates;
        lbvh->detect_edge_edge_candidates(ee_candidates);

        ipc::CandidateVector<EdgeEdgeCandidate> expected_ee_candidates;
        spatial_hash->detect_edge_edge_candidates(expected_ee_candidates);

        CHECK(ee_candidates.size() >= expected_ee_candidates.size());
        CHECK(contains_all_candidates(ee_candidates, expected_ee_candidates));
    }

    {
        ipc::CandidateVector<FaceVertexCandidate> fv_candidates;
        lbvh->detect_face_vertex_candidates(fv_candidates);

        ipc::CandidateVector<FaceVertexCandidate> expected_fv_candidates;
        spatial_hash->detect_face_vertex_candidates(expected_fv_candidates);

        CHECK(fv_candidates.size() >= expected_fv_candidates.size());
        CHECK(contains_all_candidates(fv_candidates, expected_fv_candidates));
    }

    {
        ipc::CandidateVector<EdgeFaceCandidate> ef_candidates;
        lbvh->detect_edge_face_candidates(ef_candidates);

        ipc::CandidateVector<EdgeFaceCandidate> expected_ef_candidates;
        spatial_hash->detect_edge_face_candidates(expected_ef_candidates);

        CHECK(ef_candidates.size() >= expected_ef_candidates.size());
        CHECK(contains_all_candidates(ef_candidates, expected_ef_candidates));
    }

    {
        ipc::CandidateVector<FaceFaceCandidate> ff_candidates;
        lbvh->detect_face_face_candidates(ff_candidates);

        ipc::CandidateVector<FaceFaceCandidate> expected_ff_candidates;
        spatial_hash->detect_face_face_candidates(expected_ff_candidates);

        CHECK(ff_candidates.size() >= expected_ff_candidates.size());
        CHECK(contains_all_candidates(ff_candidates, expected_ff_candidates));
    }

#ifdef IPC_TOOLKIT_WITH_PROFILER
    ipc::profiler().print();
    ipc::profiler().clear();
#endif
}

TEST_CASE(
    "Querying an LBVH with bare leaves finds every overlapping box pair",
    "[broad_phase][lbvh]")
{
    const std::string mesh =
        GENERATE("two-cubes-close.ply", "bunny (lowpoly).ply");

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(mesh, vertices, edges, faces));

    // The other set is the same mesh swept straight through itself along a
    // diagonal, so every swept vertex box contains its original vertex and
    // every query type has candidates.
    const double diagonal =
        (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff()).norm();
    const Eigen::RowVector3d offset =
        0.01 * diagonal * Eigen::RowVector3d(1, -1, 0.5).normalized();
    constexpr double inflation_radius = 1e-3;

    LBVH lbvh;
    lbvh.build(vertices, edges, faces, inflation_radius);

    AABBs this_vertex_boxes, this_edge_boxes, this_face_boxes;
    build_vertex_boxes(vertices, this_vertex_boxes, inflation_radius);
    build_edge_boxes(this_vertex_boxes, edges, this_edge_boxes);
    build_face_boxes(this_vertex_boxes, faces, this_face_boxes);

    AABBs other_vertex_boxes, other_edge_boxes, other_face_boxes;
    build_vertex_boxes(
        vertices.rowwise() - offset, vertices.rowwise() + offset,
        other_vertex_boxes, inflation_radius);
    build_edge_boxes(other_vertex_boxes, edges, other_edge_boxes);
    build_face_boxes(other_vertex_boxes, faces, other_face_boxes);

    LBVH::Leaves other_leaves;
    other_leaves.build(other_vertex_boxes, edges, faces);

    // The LBVH rounds its boxes outward to floats, so the pairs it finds sit
    // between the exact (double-precision) overlaps and the overlaps of boxes
    // padded by far more than that rounding. We compare (this id, other id)
    // pairs rather than candidates because the vertex-vertex and edge-edge
    // candidates compare as unordered pairs, which would merge (i, j) with
    // (j, i) even though i and j index different sets here.
    using Pairs = std::vector<std::pair<size_t, size_t>>;
    const double pad = 1e-6 * diagonal;
    const auto check = [&](const AABBs& a, const AABBs& b, Pairs found) {
        Pairs exact, padded;
        for (size_t i = 0; i < a.size(); ++i) {
            for (size_t j = 0; j < b.size(); ++j) {
                const double gap =
                    (a[i].min - b[j].max).max(b[j].min - a[i].max).maxCoeff();
                if (gap <= 0) {
                    exact.emplace_back(i, j);
                }
                if (gap <= pad) {
                    padded.emplace_back(i, j);
                }
            }
        }
        std::sort(found.begin(), found.end());
        REQUIRE(!exact.empty());
        CHECK(std::adjacent_find(found.begin(), found.end()) == found.end());
        CHECK(
            std::includes(
                found.begin(), found.end(), exact.begin(), exact.end()));
        CHECK(
            std::includes(
                padded.begin(), padded.end(), found.begin(), found.end()));
    };

    const auto accept_all = [](size_t, size_t) { return true; };
    // Each query's candidates, as (this id, other id) pairs.
    const auto pairs = [](const auto& candidates, auto to_pair) {
        Pairs out;
        for (const auto& c : candidates) {
            out.push_back(to_pair(c));
        }
        return out;
    };
    {
        CandidateVector<VertexVertexCandidate> found;
        lbvh.detect_vertex_vertex_candidates(other_leaves, accept_all, found);
        check(
            this_vertex_boxes, other_vertex_boxes,
            pairs(found, [](const auto& c) {
                return std::make_pair(c.vertex0_id, c.vertex1_id);
            }));
    }
    {
        CandidateVector<EdgeVertexCandidate> found;
        lbvh.detect_edge_vertex_candidates(other_leaves, accept_all, found);
        check(
            this_edge_boxes, other_vertex_boxes,
            pairs(found, [](const auto& c) {
                return std::make_pair(c.edge_id, c.vertex_id);
            }));
    }
    {
        CandidateVector<EdgeVertexCandidate> found;
        lbvh.detect_vertex_edge_candidates(other_leaves, accept_all, found);
        check(
            this_vertex_boxes, other_edge_boxes,
            pairs(found, [](const auto& c) {
                return std::make_pair(c.vertex_id, c.edge_id);
            }));
    }
    {
        CandidateVector<EdgeEdgeCandidate> found;
        lbvh.detect_edge_edge_candidates(other_leaves, accept_all, found);
        check(
            this_edge_boxes, other_edge_boxes, pairs(found, [](const auto& c) {
                return std::make_pair(c.edge0_id, c.edge1_id);
            }));
    }
    {
        CandidateVector<FaceVertexCandidate> found;
        lbvh.detect_face_vertex_candidates(other_leaves, accept_all, found);
        check(
            this_face_boxes, other_vertex_boxes,
            pairs(found, [](const auto& c) {
                return std::make_pair(c.face_id, c.vertex_id);
            }));
    }
    {
        CandidateVector<FaceVertexCandidate> found;
        lbvh.detect_vertex_face_candidates(other_leaves, accept_all, found);
        check(
            this_vertex_boxes, other_face_boxes,
            pairs(found, [](const auto& c) {
                return std::make_pair(c.vertex_id, c.face_id);
            }));
    }
    {
        CandidateVector<EdgeFaceCandidate> found;
        lbvh.detect_edge_face_candidates(other_leaves, accept_all, found);
        check(
            this_edge_boxes, other_face_boxes, pairs(found, [](const auto& c) {
                return std::make_pair(c.edge_id, c.face_id);
            }));
    }
    {
        CandidateVector<EdgeFaceCandidate> found;
        lbvh.detect_face_edge_candidates(other_leaves, accept_all, found);
        check(
            this_face_boxes, other_edge_boxes, pairs(found, [](const auto& c) {
                return std::make_pair(c.face_id, c.edge_id);
            }));
    }
    {
        CandidateVector<FaceFaceCandidate> found;
        lbvh.detect_face_face_candidates(other_leaves, accept_all, found);
        check(
            this_face_boxes, other_face_boxes, pairs(found, [](const auto& c) {
                return std::make_pair(c.face0_id, c.face1_id);
            }));
    }
}

TEST_CASE("LBVH single-primitive trees", "[broad_phase][lbvh]")
{
    // A BVH over a single primitive is one node, which is both the root and a
    // leaf. When such a BVH is the traversal TARGET the descent takes a
    // dedicated branch, because the root cannot be descended into. Only two
    // detections put a BVH there that can have one node -- face-vertex (the
    // face BVH) and edge-face (the edge BVH) -- and the meshes the other tests
    // load never reduce either to a single primitive.
    //
    // One face and one edge, sharing no vertices so the connectivity filter
    // keeps the pair, and inflated enough that the AABBs actually overlap.
    Eigen::MatrixXd vertices(5, 3);
    vertices << 0.00, 0.00, 0.00, // 0 |
        1.00, 0.00, 0.00,         // 1 |- the face
        0.00, 1.00, 0.00,         // 2 |
        0.05, 0.05, 0.05,         // 3 |- the edge
        0.15, 0.05, 0.05;         // 4 |

    Eigen::MatrixXi edges(1, 2);
    edges << 3, 4;

    Eigen::MatrixXi faces(1, 3);
    faces << 0, 1, 2;

    constexpr double inflation_radius = 0.1;

    LBVH lbvh;
    lbvh.build(vertices, edges, faces, inflation_radius);

    BruteForce brute_force;
    brute_force.build(vertices, edges, faces, inflation_radius);

    // The branch under test is only reached if these really are single nodes.
    REQUIRE(lbvh.face_nodes().size() == 1);
    REQUIRE(lbvh.edge_nodes().size() == 1);

    // The LBVH rounds its AABBs outward to floats, so it may report a superset
    // of the exact (double-precision) brute-force set, never a subset.
    {
        ipc::CandidateVector<FaceVertexCandidate> fv_candidates, expected;
        lbvh.detect_face_vertex_candidates(fv_candidates);
        brute_force.detect_face_vertex_candidates(expected);

        // Without this the checks below would pass on an empty set, which is
        // exactly what a broken single-node branch would produce.
        REQUIRE(!expected.empty());
        CHECK(fv_candidates.size() >= expected.size());
        CHECK(contains_all_candidates(fv_candidates, expected));
    }

    {
        ipc::CandidateVector<EdgeFaceCandidate> ef_candidates, expected;
        lbvh.detect_edge_face_candidates(ef_candidates);
        brute_force.detect_edge_face_candidates(expected);

        REQUIRE(!expected.empty());
        CHECK(ef_candidates.size() >= expected.size());
        CHECK(contains_all_candidates(ef_candidates, expected));
    }

    // The remaining types traverse multi-node targets here, but are cheap to
    // check on a mesh this small.
    {
        ipc::CandidateVector<VertexVertexCandidate> vv_candidates, expected;
        lbvh.detect_vertex_vertex_candidates(vv_candidates);
        brute_force.detect_vertex_vertex_candidates(expected);
        CHECK(contains_all_candidates(vv_candidates, expected));
    }

    {
        ipc::CandidateVector<EdgeVertexCandidate> ev_candidates, expected;
        lbvh.detect_edge_vertex_candidates(ev_candidates);
        brute_force.detect_edge_vertex_candidates(expected);
        REQUIRE(!expected.empty());
        CHECK(contains_all_candidates(ev_candidates, expected));
    }

    // The device build reaches the same branch through the same shared code;
    // its parity with these trees is checked in test_gpu_lbvh.cu, where a
    // missing GPU skips rather than fails.
}

// A planar mesh with no inflation has zero-width vertex boxes along z, so the
// Morton normalization domain is degenerate on that axis. The reciprocal width
// must be 0 there, not infinity: 0 * inf is NaN, and converting NaN to an
// integer code is undefined. The tree must still be valid and complete.
TEST_CASE("LBVH degenerate domain", "[broad_phase][lbvh]")
{
    // A 4x4 grid of vertices in the z = 0 plane, triangulated.
    constexpr int N = 4;
    Eigen::MatrixXd vertices(N * N, 3);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            vertices.row(N * i + j) << i, j, 0.0;
        }
    }
    Eigen::MatrixXi faces(2 * (N - 1) * (N - 1), 3);
    for (int i = 0, f = 0; i < N - 1; ++i) {
        for (int j = 0; j < N - 1; ++j) {
            const int v00 = N * i + j, v10 = v00 + N;
            faces.row(f++) << v00, v10, v00 + 1;
            faces.row(f++) << v10, v10 + 1, v00 + 1;
        }
    }
    Eigen::MatrixXi edges;
    igl::edges(faces, edges);

    // Inflation 0 keeps the z extent of every box exactly zero.
    LBVH lbvh;
    lbvh.build(vertices, edges, faces, /*inflation_radius=*/0);

    check_valid_lbvh_nodes(lbvh.vertex_nodes());
    check_valid_lbvh_nodes(lbvh.edge_nodes());
    check_valid_lbvh_nodes(lbvh.face_nodes());

    // And the result still matches brute force (a superset, as usual).
    BruteForce brute_force;
    brute_force.build(vertices, edges, faces, 0);
    {
        ipc::CandidateVector<EdgeEdgeCandidate> candidates, expected;
        lbvh.detect_edge_edge_candidates(candidates);
        brute_force.detect_edge_edge_candidates(expected);
        REQUIRE(!expected.empty()); // coplanar neighbors do overlap
        CHECK(contains_all_candidates(candidates, expected));
    }
    {
        ipc::CandidateVector<FaceVertexCandidate> candidates, expected;
        lbvh.detect_face_vertex_candidates(candidates);
        brute_force.detect_face_vertex_candidates(expected);
        REQUIRE(!expected.empty());
        CHECK(contains_all_candidates(candidates, expected));
    }
}

TEST_CASE(
    "Benchmark LBVH::detect_edge_edge_candidates",
    "[!benchmark][broad_phase][lbvh]")
{
    constexpr double inflation_radius = 0;

    std::string mesh_t0, mesh_t1;
    SECTION("Two cubes")
    {
        mesh_t0 = "two-cubes-far.ply";
        mesh_t1 = "two-cubes-intersecting.ply";
    }
    SECTION("Cloth-Ball")
    {
        mesh_t0 = "cloth_ball92.ply";
        mesh_t1 = "cloth_ball93.ply";
    }
#ifdef NDEBUG
    SECTION("Armadillo-Rollers")
    {
        mesh_t0 = "armadillo-rollers/326.ply";
        mesh_t1 = "armadillo-rollers/327.ply";
    }
    SECTION("Cloth-Funnel")
    {
        mesh_t0 = "cloth-funnel/227.ply";
        mesh_t1 = "cloth-funnel/228.ply";
    }
    SECTION("N-Body-Simulation")
    {
        mesh_t0 = "n-body-simulation/balls16_18.ply";
        mesh_t1 = "n-body-simulation/balls16_19.ply";
    }
    SECTION("Rod-Twist")
    {
        mesh_t0 = "rod-twist/3036.ply";
        mesh_t1 = "rod-twist/3037.ply";
    }
#endif
    SECTION("Puffer-Ball")
    {
        mesh_t0 = "puffer-ball/20.ply";
        mesh_t1 = "puffer-ball/21.ply";
    }

    Eigen::MatrixXd vertices_t0, vertices_t1;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(mesh_t0, vertices_t0, edges, faces));
    REQUIRE(tests::load_mesh(mesh_t1, vertices_t1, edges, faces));

    const std::shared_ptr<LBVH> lbvh = std::make_shared<LBVH>();
    lbvh->build(vertices_t0, vertices_t1, edges, faces, inflation_radius);

    BENCHMARK("LBVH::detect_edge_edge_candidates")
    {
        ipc::CandidateVector<EdgeEdgeCandidate> ee_candidates;
        lbvh->detect_edge_edge_candidates(ee_candidates);
        return ee_candidates.size();
    };
    // The cuda::LBVH counterpart lives in test_gpu_lbvh.cu, behind the GPU
    // skip.
}

TEST_CASE("Benchmark LBVH::build", "[!benchmark][broad_phase][lbvh]")
{
    constexpr double inflation_radius = 0;

    struct Scene {
        std::string name, mesh_t0, mesh_t1;
    };

#ifdef NDEBUG
    constexpr int NUM_SCENES = 6;
#else
    constexpr int NUM_SCENES = 1;
#endif

    const std::array<Scene, NUM_SCENES> scenes = { {
        Scene { "Cloth-Ball", "cloth_ball92.ply", "cloth_ball93.ply" },
#ifdef NDEBUG
        Scene { "Cloth-Funnel", "cloth-funnel/227.ply",
                "cloth-funnel/228.ply" },
        Scene { "Armadillo-Rollers", "armadillo-rollers/326.ply",
                "armadillo-rollers/327.ply" },
        Scene { "Rod-Twist", "rod-twist/3036.ply", "rod-twist/3037.ply" },
        Scene { "N-Body-Simulation", "n-body-simulation/balls16_18.ply",
                "n-body-simulation/balls16_19.ply" },
        Scene { "Puffer-Ball", "puffer-ball/20.ply", "puffer-ball/21.ply" },
#endif
    } };

    for (const auto& [scene, mesh_t0, mesh_t1] : scenes) {
        Eigen::MatrixXd vertices_t0, vertices_t1;
        Eigen::MatrixXi edges, faces;
        REQUIRE(tests::load_mesh(mesh_t0, vertices_t0, edges, faces));
        REQUIRE(tests::load_mesh(mesh_t1, vertices_t1, edges, faces));

        const std::shared_ptr<LBVH> lbvh = std::make_shared<LBVH>();

        BENCHMARK(fmt::format("LBVH::build [{}]", scene))
        {
            lbvh->build(
                vertices_t0, vertices_t1, edges, faces, inflation_radius);
            return lbvh->edge_nodes().size();
        };
        // The cuda::LBVH counterpart lives in test_gpu_lbvh.cu, behind the
        // GPU skip.
    }
}
TEST_CASE("LBVH distance filter", "[broad_phase][lbvh][distance_filter]")
{
    std::string mesh_name = "cloth_ball92.ply";
#ifdef NDEBUG
    SECTION("Cloth-Ball") { mesh_name = "cloth_ball92.ply"; }
    SECTION("Cloth-Funnel") { mesh_name = "cloth-funnel/227.ply"; }
#endif

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(mesh_name, vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();
    const double inflation_radius = dhat / 2; // NormalCollisions convention

    // One build serves every query: the plain AABB set, the exact live
    // subset (distance < dhat), and a widened one. The widened threshold
    // exceeds 2 * inflation_radius, so the AABB stage may prune pairs it
    // would keep; that only strengthens the subset checks below.
    LBVH bvh;
    bvh.build(vertices, edges, faces, inflation_radius);

    const std::optional<BroadPhase::DistanceFilter> no_filter;
    const BroadPhase::DistanceFilter exact { dhat };
    const BroadPhase::DistanceFilter widened { dhat, 0.5 };

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };

    const auto check = [&](auto detect, auto distance_sq) {
        using CandidateVectorT = decltype(detect(no_filter));

        const auto plain_set = detect(no_filter);
        const auto filtered_set = detect(exact);
        const auto widened_set = detect(widened);

        // Reference: the plain set post-filtered by the exact distance.
        CandidateVectorT expected;
        for (const auto& candidate : plain_set) {
            if (distance_sq(candidate) < dhat * dhat) {
                expected.push_back(candidate);
            }
        }

        // margin = 0 emits exactly the live set: both sides make the
        // decision with the same double-precision distance functions.
        const auto sorted_filtered = sorted(filtered_set);
        REQUIRE(sorted_filtered == sorted(expected));

        // margin > 0 emits a superset of the live set and a subset of the
        // plain AABB set.
        const auto sorted_widened = sorted(widened_set);
        CHECK(
            std::includes(
                sorted_widened.begin(), sorted_widened.end(),
                sorted_filtered.begin(), sorted_filtered.end()));
        const auto sorted_plain = sorted(plain_set);
        CHECK(
            std::includes(
                sorted_plain.begin(), sorted_plain.end(),
                sorted_widened.begin(), sorted_widened.end()));
    };

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<EdgeEdgeCandidate> c;
            bvh.detect_edge_edge_candidates(c, f);
            return c;
        },
        [&](const EdgeEdgeCandidate& c) {
            return edge_edge_distance(
                vertices.row(edges(c.edge0_id, 0)),
                vertices.row(edges(c.edge0_id, 1)),
                vertices.row(edges(c.edge1_id, 0)),
                vertices.row(edges(c.edge1_id, 1)));
        });

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<FaceVertexCandidate> c;
            bvh.detect_face_vertex_candidates(c, f);
            return c;
        },
        [&](const FaceVertexCandidate& c) {
            return point_triangle_distance(
                vertices.row(c.vertex_id), vertices.row(faces(c.face_id, 0)),
                vertices.row(faces(c.face_id, 1)),
                vertices.row(faces(c.face_id, 2)));
        });

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<VertexVertexCandidate> c;
            bvh.detect_vertex_vertex_candidates(c, f);
            return c;
        },
        [&](const VertexVertexCandidate& c) {
            return point_point_distance(
                vertices.row(c.vertex0_id), vertices.row(c.vertex1_id));
        });

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<EdgeVertexCandidate> c;
            bvh.detect_edge_vertex_candidates(c, f);
            return c;
        },
        [&](const EdgeVertexCandidate& c) {
            return point_edge_distance(
                vertices.row(c.vertex_id), vertices.row(edges(c.edge_id, 0)),
                vertices.row(edges(c.edge_id, 1)));
        });

    // EF and FF are not distance-typed: the filter must leave them alone.
    Candidates plain_candidates, filtered_candidates;
    bvh.detect_collision_candidates(plain_candidates, /*all_types=*/true);
    bvh.detect_collision_candidates(
        filtered_candidates, /*all_types=*/true, exact);
    REQUIRE(
        sorted(plain_candidates.ef_candidates)
        == sorted(filtered_candidates.ef_candidates));
    REQUIRE(
        sorted(plain_candidates.ff_candidates)
        == sorted(filtered_candidates.ff_candidates));
}

// A pair of primitives with thicknesses activates within the sum of its
// thicknesses plus dhat, so culling at (1 + margin) * dhat would drop live
// pairs. Candidates::build drops the filter for thickness meshes, so the
// filtered output must be the plain AABB set, not a culled one.
TEST_CASE(
    "LBVH distance filter ignores thickness meshes",
    "[broad_phase][lbvh][distance_filter]")
{
    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh("cloth_ball92.ply", vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();

    CollisionMesh mesh(vertices, edges, faces);
    mesh.set_vertex_thickness(
        Eigen::VectorXd::Constant(mesh.num_vertices(), dhat));

    LBVH plain, filtered;

    Candidates plain_candidates, filtered_candidates;
    plain_candidates.build(mesh, vertices, dhat / 2, &plain);
    filtered_candidates.build(
        mesh, vertices, dhat / 2, &filtered, /*all_types=*/false,
        BroadPhase::DistanceFilter { dhat });

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };

    REQUIRE(!plain_candidates.ee_candidates.empty());
    CHECK(
        sorted(filtered_candidates.ee_candidates)
        == sorted(plain_candidates.ee_candidates));
    CHECK(
        sorted(filtered_candidates.fv_candidates)
        == sorted(plain_candidates.fv_candidates));
    CHECK(
        sorted(filtered_candidates.ev_candidates)
        == sorted(plain_candidates.ev_candidates));
    CHECK(
        sorted(filtered_candidates.vv_candidates)
        == sorted(plain_candidates.vv_candidates));
}

// A dynamic build's boxes span two positions per vertex, so there is no one
// position to measure from and a filter culls nothing.
TEST_CASE(
    "LBVH forgets its static positions on any other build",
    "[broad_phase][lbvh][distance_filter]")
{
    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh("cloth_ball92.ply", vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();
    const BroadPhase::DistanceFilter filter { dhat };

    LBVH bvh;
    bvh.build(vertices, edges, faces, dhat / 2);

    CandidateVector<EdgeEdgeCandidate> plain, filtered;
    bvh.detect_edge_edge_candidates(plain);
    bvh.detect_edge_edge_candidates(filtered, filter);
    REQUIRE(!filtered.empty());
    REQUIRE(filtered.size() < plain.size());

    SECTION("dynamic build")
    {
        Eigen::MatrixXd vertices_t1 = vertices;
        vertices_t1.col(1).array() += dhat;
        bvh.build(vertices, vertices_t1, edges, faces, dhat / 2);
    }
    SECTION("prebuilt AABBs")
    {
        AABBs vertex_boxes;
        build_vertex_boxes(vertices, vertex_boxes, dhat / 2);
        bvh.build(vertex_boxes, edges, faces, 3);
    }

    // With no positions to measure from, the filter culls nothing.
    bvh.detect_edge_edge_candidates(plain);
    bvh.detect_edge_edge_candidates(filtered, filter);
    CHECK(filtered.size() == plain.size());

    // A static build restores them.
    bvh.build(vertices, edges, faces, dhat / 2);
    bvh.detect_edge_edge_candidates(plain);
    bvh.detect_edge_edge_candidates(filtered, filter);
    CHECK(filtered.size() < plain.size());
}

// In 2D the filter pads z = 0 and the 3D distance functions degenerate
// correctly; pin that against a brute-force post-filter of the plain AABB
// set for the 2D candidate types (VV, EV, EE).
TEST_CASE("LBVH distance filter 2D", "[broad_phase][lbvh][distance_filter]")
{
    // Two concentric polyline rings whose gap is a quarter of dhat: the
    // inner/outer pairs straddle the threshold at various angles.
    constexpr int N = 64;
    constexpr double R = 1.0;
    const double dhat = GENERATE(1e-1, 1e-2);
    const double r = R - dhat / 4;

    Eigen::MatrixXd vertices(2 * N, 2);
    Eigen::MatrixXi edges(2 * N, 2), faces;
    for (int i = 0; i < N; i++) {
        const double a = 2 * static_cast<double>(EIGEN_PI) * i / N;
        vertices(i, 0) = R * cos(a);
        vertices(i, 1) = R * sin(a);
        vertices(N + i, 0) = r * cos(a);
        vertices(N + i, 1) = r * sin(a);
        edges.row(i) << i, (i + 1) % N;
        edges.row(N + i) << N + i, N + (i + 1) % N;
    }

    LBVH bvh;
    bvh.build(vertices, edges, faces, dhat / 2);
    const BroadPhase::DistanceFilter filter { dhat };

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };
    const auto pad = [&](const Eigen::Index v) {
        return Eigen::Vector3d(vertices(v, 0), vertices(v, 1), 0.0);
    };

    const auto check = [&](auto detect, auto distance_sq) {
        using CandidateVectorT = decltype(detect(std::nullopt));
        const auto plain_set = detect(std::nullopt);
        const auto filtered_set = detect(filter);
        CandidateVectorT expected;
        for (const auto& candidate : plain_set) {
            if (distance_sq(candidate) < dhat * dhat) {
                expected.push_back(candidate);
            }
        }
        REQUIRE(!expected.empty());
        REQUIRE(sorted(filtered_set) == sorted(expected));
    };

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<VertexVertexCandidate> c;
            bvh.detect_vertex_vertex_candidates(c, f);
            return c;
        },
        [&](const VertexVertexCandidate& c) {
            return point_point_distance(pad(c.vertex0_id), pad(c.vertex1_id));
        });

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<EdgeVertexCandidate> c;
            bvh.detect_edge_vertex_candidates(c, f);
            return c;
        },
        [&](const EdgeVertexCandidate& c) {
            return point_edge_distance(
                pad(c.vertex_id), pad(edges(c.edge_id, 0)),
                pad(edges(c.edge_id, 1)));
        });

    check(
        [&](const std::optional<BroadPhase::DistanceFilter>& f) {
            CandidateVector<EdgeEdgeCandidate> c;
            bvh.detect_edge_edge_candidates(c, f);
            return c;
        },
        [&](const EdgeEdgeCandidate& c) {
            return edge_edge_distance(
                pad(edges(c.edge0_id, 0)), pad(edges(c.edge0_id, 1)),
                pad(edges(c.edge1_id, 0)), pad(edges(c.edge1_id, 1)));
        });
}

// The deprecated dmin widens the activation window to dmin + dhat; the
// filter's threshold must widen with it or active pairs get culled.
TEST_CASE(
    "LBVH distance filter respects dmin",
    "[broad_phase][lbvh][distance_filter]")
{
    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh("cloth_ball92.ply", vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();
    const double dmin = 0.5 * dhat;

    CollisionMesh mesh(vertices, edges, faces);

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };

    // Candidate level: a filter widened by dmin keeps exactly the pairs
    // within dmin + dhat of the plain set.
    {
        const double inflation_radius = 0.5 * (dhat + dmin);
        LBVH plain_bp, filtered_bp;
        Candidates plain_candidates, filtered_candidates;
        plain_candidates.build(mesh, vertices, inflation_radius, &plain_bp);
        filtered_candidates.build(
            mesh, vertices, inflation_radius, &filtered_bp,
            /*all_types=*/false, BroadPhase::DistanceFilter { dhat, 0, dmin });

        const double threshold_sq = (dhat + dmin) * (dhat + dmin);
        CandidateVector<EdgeEdgeCandidate> expected;
        for (const auto& c : plain_candidates.ee_candidates) {
            const double d = edge_edge_distance(
                vertices.row(edges(c.edge0_id, 0)),
                vertices.row(edges(c.edge0_id, 1)),
                vertices.row(edges(c.edge1_id, 0)),
                vertices.row(edges(c.edge1_id, 1)));
            if (d < threshold_sq) {
                expected.push_back(c);
            }
        }
        REQUIRE(!expected.empty());
        REQUIRE(sorted(filtered_candidates.ee_candidates) == sorted(expected));
    }

    // End to end: NormalCollisions::build with a distance filter must
    // produce the same collision set as the unfiltered build. A pair at
    // 1.2 * dhat is active with dmin = 0.5 * dhat; culling at dhat alone
    // would lose it.
    {
        NormalCollisions plain, filtered;
        LBVH plain_bp, filtered_bp;
        plain.build(mesh, vertices, dhat, dmin, &plain_bp);
        filtered.build(
            mesh, vertices, BroadPhase::DistanceFilter { dhat, 0.0, dmin },
            &filtered_bp);

        REQUIRE(!plain.empty());
        REQUIRE(plain.size() == filtered.size());
        CHECK(plain.vv_collisions.size() == filtered.vv_collisions.size());
        CHECK(plain.ev_collisions.size() == filtered.ev_collisions.size());
        CHECK(plain.fv_collisions.size() == filtered.fv_collisions.size());

        // The builder visits fewer candidates on the filtered side, so the
        // collision order differs; compare the EE sets by their ids.
        const auto ee_ids = [&](const NormalCollisions& collisions) {
            std::vector<std::pair<index_t, index_t>> ids;
            ids.reserve(collisions.ee_collisions.size());
            for (const auto& c : collisions.ee_collisions) {
                ids.emplace_back(c.edge0_id, c.edge1_id);
            }
            std::sort(ids.begin(), ids.end());
            return ids;
        };
        REQUIRE(ee_ids(plain) == ee_ids(filtered));
    }
}

TEST_CASE(
    "Candidates::build with a distance filter",
    "[broad_phase][lbvh][distance_filter]")
{
    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh("cloth_ball92.ply", vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();
    const BroadPhase::DistanceFilter filter { dhat };

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };

    CollisionMesh mesh(vertices, edges, faces);

    Candidates reference;
    {
        LBVH bp;
        reference.build(
            mesh, vertices, 0.5 * filter.threshold(), &bp, /*all_types=*/false,
            filter);
    }
    REQUIRE(!reference.ee_candidates.empty());

    SECTION("An inflation radius that is too small is raised")
    {
        Candidates candidates;
        LBVH bp;
        candidates.build(
            mesh, vertices, /*inflation_radius=*/0, &bp, /*all_types=*/false,
            filter);
        CHECK(
            sorted(candidates.ee_candidates)
            == sorted(reference.ee_candidates));
        CHECK(
            sorted(candidates.fv_candidates)
            == sorted(reference.fv_candidates));
    }

    SECTION("A mesh with thickness is built without the filter")
    {
        mesh.set_face_thickness(
            Eigen::VectorXd::Constant(mesh.num_faces(), 1e-12));
        REQUIRE(mesh.has_thickness());

        LBVH plain_bp, filtered_bp;
        Candidates plain, filtered;
        plain.build(mesh, vertices, 0.5 * filter.threshold(), &plain_bp);
        filtered.build(
            mesh, vertices, 0.5 * filter.threshold(), &filtered_bp,
            /*all_types=*/false, filter);
        CHECK(sorted(filtered.ee_candidates) == sorted(plain.ee_candidates));
        CHECK(sorted(filtered.fv_candidates) == sorted(plain.fv_candidates));
    }
}
