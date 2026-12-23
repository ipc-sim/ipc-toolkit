#include <ipc/candidates/candidate_vector.hpp>
#include <tests/config.hpp>
#include <tests/broad_phase/brute_force_comparison.hpp>
#include <tests/utils.hpp>

#include <ipc/broad_phase/brute_force.hpp>
#include <ipc/broad_phase/create_broad_phase.hpp>
#include <ipc/broad_phase/hash_grid.hpp>
#include <ipc/broad_phase/spatial_hash.hpp>
#include <ipc/broad_phase/sweep_and_prune.hpp>
#include <ipc/candidates/candidates.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>

#include <igl/edges.h>
#include <igl/readCSV.h>
#include <igl/readDMAT.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <optional>

using namespace ipc;

namespace {
class SingleCellHashGrid : public HashGrid {
public:
    using HashGrid::build;

protected:
    void build(
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces) override
    {
        BroadPhase::build(edges, faces);
        Eigen::Array3d lo, hi;
        compute_mesh_aabb(lo, hi);
        resize(lo, hi, (hi - lo).maxCoeff() + 1.);
        insert_boxes();
    }
};

class UnitCellHashGrid : public HashGrid {
public:
    using HashGrid::build;

protected:
    void build(
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces) override
    {
        BroadPhase::build(edges, faces);
        Eigen::Array3d lo, hi;
        compute_mesh_aabb(lo, hi);
        resize(lo.floor(), hi.ceil(), 1.);
        insert_boxes();
    }
};

using CandidateIDs = std::array<index_t, 2>;
CandidateIDs candidate_ids(const VertexVertexCandidate& c)
{
    return { { c.vertex0_id, c.vertex1_id } };
}
CandidateIDs candidate_ids(const EdgeVertexCandidate& c)
{
    return { { c.edge_id, c.vertex_id } };
}
CandidateIDs candidate_ids(const EdgeEdgeCandidate& c)
{
    return { { c.edge0_id, c.edge1_id } };
}
CandidateIDs candidate_ids(const FaceVertexCandidate& c)
{
    return { { c.face_id, c.vertex_id } };
}
CandidateIDs candidate_ids(const EdgeFaceCandidate& c)
{
    return { { c.edge_id, c.face_id } };
}
CandidateIDs candidate_ids(const FaceFaceCandidate& c)
{
    return { { c.face0_id, c.face1_id } };
}

template <typename Candidate>
std::vector<CandidateIDs>
candidate_ids(const CandidateVector<Candidate>& candidates)
{
    std::vector<CandidateIDs> result;
    result.reserve(candidates.size());
    for (const auto& candidate : candidates) {
        result.push_back(candidate_ids(candidate));
    }
    return result;
}

void check_all_hash_grid_relations(HashGrid& grid, BruteForce& reference)
{
#define COMPARE_RELATION(TYPE, METHOD)                                         \
    {                                                                          \
        CandidateVector<TYPE> actual, expected;                                \
        grid.METHOD(actual);                                                   \
        reference.METHOD(expected);                                            \
        CHECK(std::is_sorted(actual.begin(), actual.end()));                   \
        std::sort(expected.begin(), expected.end());                           \
        CHECK(                                                                 \
            std::adjacent_find(actual.begin(), actual.end()) == actual.end()); \
        CHECK(candidate_ids(actual) == candidate_ids(expected));               \
    }
    COMPARE_RELATION(VertexVertexCandidate, detect_vertex_vertex_candidates)
    COMPARE_RELATION(EdgeVertexCandidate, detect_edge_vertex_candidates)
    COMPARE_RELATION(EdgeEdgeCandidate, detect_edge_edge_candidates)
    COMPARE_RELATION(FaceVertexCandidate, detect_face_vertex_candidates)
    COMPARE_RELATION(EdgeFaceCandidate, detect_edge_face_candidates)
    COMPARE_RELATION(FaceFaceCandidate, detect_face_face_candidates)
#undef COMPARE_RELATION
}
} // namespace

TEST_CASE(
    "HashGrid cell groups preserve all candidate relations",
    "[broad_phase][hash_grid][regression]")
{
    const int dim = GENERATE(2, 3);
    const bool swept = GENERATE(false, true);
    const int filter = GENERATE(0, 1, 2);
    const bool single_cell = GENERATE(false, true);
    CAPTURE(dim, swept, filter, single_cell);
    Eigen::MatrixXd V(132, dim);
    for (int i = 0; i < V.rows(); ++i) {
        V(i, 0) = (i % 11) * .02 - .1;
        V(i, 1) = ((i / 11) % 7) * .03 - .08;
        if (dim == 3) {
            V(i, 2) = (i % 5) * .01;
        }
    }
    Eigen::MatrixXd V1 = V;
    for (int i = 0; i < V.rows(); ++i) {
        V1(i, 0) += (i % 3 - 1) * .04;
    }
    Eigen::MatrixXi E(100, 2), F(80, 3);
    for (int i = 0; i < E.rows(); ++i) {
        E.row(i) << i % V.rows(), (i + 3) % V.rows();
    }
    for (int i = 0; i < F.rows(); ++i) {
        F.row(i) << (i * 3) % V.rows(), (i * 3 + 1) % V.rows(),
            (i * 3 + 2) % V.rows();
    }
    HashGrid ordinary;
    SingleCellHashGrid dense;
    HashGrid& grid = single_cell ? static_cast<HashGrid&>(dense) : ordinary;
    BruteForce reference;
    if (filter == 1) {
        grid.can_vertices_collide = [](size_t a, size_t b) {
            return (a + b) % 3 != 0 && a % 5 != b % 5;
        };
    } else if (filter == 2) {
        grid.can_vertices_collide = [](size_t, size_t) { return false; };
    }
    reference.can_vertices_collide = grid.can_vertices_collide;
    for (double inflation : { 0., .02, .3 }) {
        CAPTURE(inflation);
        if (swept) {
            grid.build(V, V1, E, F, inflation);
            reference.build(V, V1, E, F, inflation);
        } else {
            grid.build(V, E, F, inflation);
            reference.build(V, E, F, inflation);
        }
        check_all_hash_grid_relations(grid, reference);
    }
    grid.clear();
    reference.clear();
    check_all_hash_grid_relations(grid, reference);
    grid.build(V, E, F, .02);
    reference.build(V, E, F, .02);
    check_all_hash_grid_relations(grid, reference);
}

TEST_CASE(
    "HashGrid cell groups handle empty primitive relations",
    "[broad_phase][hash_grid][regression]")
{
    Eigen::MatrixXd V(5, 3);
    V << 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1;
    Eigen::MatrixXi E(0, 2), F(0, 3);
    const int primitives = GENERATE(0, 1, 2);
    if (primitives == 1) {
        E.resize(1, 2);
        E << 0, 1;
    }
    if (primitives == 2) {
        F.resize(1, 3);
        F << 0, 1, 2;
    }
    HashGrid grid;
    BruteForce reference;
    grid.build(V, E, F, .02);
    reference.build(V, E, F, .02);
    check_all_hash_grid_relations(grid, reference);
}

TEST_CASE(
    "HashGrid cell batches preserve exact candidate IDs and order",
    "[broad_phase][hash_grid][regression]")
{
    // Exercise full and partial batches for same-type and cross-type queries.
    const int num_cells = GENERATE(65535, 65536, 65537);
    Eigen::MatrixXd V(4 * num_cells, 3);
    Eigen::MatrixXi E(num_cells, 2), F(0, 3);
    std::vector<CandidateIDs> expected_vv, expected_ev;
    expected_vv.reserve(2 * num_cells);
    expected_ev.reserve(2 * num_cells);
    for (int c = 0; c < num_cells; ++c) {
        V.row(4 * c) << c + .25, .25, .25;
        V.row(4 * c + 1) = V.row(4 * c);
        V.row(4 * c + 2) << c + .75, .25, .25;
        V.row(4 * c + 3) = V.row(4 * c + 2);
        E.row(c) << 4 * c, 4 * c + 2;
        expected_vv.push_back({ { 4 * c, 4 * c + 1 } });
        expected_vv.push_back({ { 4 * c + 2, 4 * c + 3 } });
        expected_ev.push_back({ { c, 4 * c + 1 } });
        expected_ev.push_back({ { c, 4 * c + 3 } });
    }
    UnitCellHashGrid grid;
    grid.build(V, E, F);
    CandidateVector<VertexVertexCandidate> vv;
    CandidateVector<EdgeVertexCandidate> ev;
    grid.detect_vertex_vertex_candidates(vv);
    grid.detect_edge_vertex_candidates(ev);
    CHECK(candidate_ids(vv) == expected_vv);
    CHECK(candidate_ids(ev) == expected_ev);
}

TEST_CASE(
    "HashGrid filters cell pairs before testing AABB overlap",
    "[broad_phase][hash_grid][regression]")
{
    Eigen::MatrixXd V(2, 3);
    V << 0, 0, 0, 1, 0, 0;
    Eigen::MatrixXi E(0, 2), F(0, 3);
    std::atomic<int> calls { 0 };
    SingleCellHashGrid grid;
    grid.can_vertices_collide = [&](size_t, size_t) {
        ++calls;
        return false;
    };
    grid.build(V, E, F);
    CandidateVector<VertexVertexCandidate> candidates;
    grid.detect_vertex_vertex_candidates(candidates);
    CHECK(candidates.empty());
    CHECK(calls.load() == 1);
}

void test_face_face_broad_phase(
    const CollisionMesh& mesh,
    const Eigen::MatrixXd& V0,
    const std::optional<Eigen::MatrixXd>& V1,
    const std::shared_ptr<BroadPhase> broad_phase,
    double inflation_radius)
{
    REQUIRE(broad_phase != nullptr);

    // Face-face collisions
    if (mesh.num_faces() == 0 || broad_phase->name() == "BruteForce") {
        // Skipping face-face broad phase test for 2D or BruteForce
        return;
    }

    broad_phase->can_vertices_collide = mesh.can_collide;
    if (V1.has_value()) {
        broad_phase->build(
            V0, V1.value(), mesh.edges(), mesh.faces(), inflation_radius);
    } else {
        broad_phase->build(V0, mesh.edges(), mesh.faces(), inflation_radius);
    }
    ipc::CandidateVector<FaceFaceCandidate> ff_candidates;
    broad_phase->detect_face_face_candidates(ff_candidates);

    BruteForce bf;
    bf.can_vertices_collide = mesh.can_collide;
    if (V1.has_value()) {
        bf.build(V0, V1.value(), mesh.edges(), mesh.faces(), inflation_radius);
    } else {
        bf.build(V0, mesh.edges(), mesh.faces(), inflation_radius);
    }
    ipc::CandidateVector<FaceFaceCandidate> bf_ff_candidates;
    bf.detect_face_face_candidates(bf_ff_candidates);

    CHECK(!ff_candidates.empty());
    CHECK(ff_candidates.size() == bf_ff_candidates.size());
}

void test_broad_phase(
    const CollisionMesh& mesh,
    const Eigen::MatrixXd& V0,
    const Eigen::MatrixXd& V1,
    const std::shared_ptr<BroadPhase> broad_phase,
    const bool expect_collision = true,
    const std::string& cached_bf_candidates = "")
{
    REQUIRE(broad_phase != nullptr);

    CAPTURE(broad_phase->name());
    REQUIRE(V0.rows() == mesh.num_vertices());
    REQUIRE(V1.rows() == mesh.num_vertices());

    double inflation_radius = 0;

    Candidates candidates;
    candidates.build(mesh, V0, V1, inflation_radius, broad_phase.get());

    if (expect_collision) {
        CHECK(!candidates.is_step_collision_free(mesh, V0, V1));
    }

    if (broad_phase->name() != "BruteForce") {
        brute_force_comparison(
            mesh, V0, V1, candidates, inflation_radius, cached_bf_candidates);
    }

    // Face-face collisions
    test_face_face_broad_phase(mesh, V0, V1, broad_phase, 0);
}

std::shared_ptr<Candidates> test_broad_phase(
    const CollisionMesh& mesh,
    const Eigen::MatrixXd& V,
    const std::shared_ptr<BroadPhase> broad_phase,
    double inflation_radius,
    const std::string& cached_bf_candidates = "")
{
    REQUIRE(broad_phase != nullptr);

    CAPTURE(broad_phase->name());
    REQUIRE(V.rows() == mesh.num_vertices());

    auto candidates = std::make_shared<Candidates>();
    candidates->build(mesh, V, inflation_radius, broad_phase.get());

    if (broad_phase->name() != "BruteForce") {
        brute_force_comparison(
            mesh, V, V, *candidates, inflation_radius, cached_bf_candidates);
    }

    // Face-face collisions
    test_face_face_broad_phase(
        mesh, V, std::nullopt, broad_phase, inflation_radius);

    return candidates;
}

TEST_CASE("Vertex-Vertex Broad Phase", "[ccd][broad_phase][2D]")
{
    Eigen::MatrixXd V0(4, 2);
    V0.row(0) << 1.11111, 0.5;  // edge 0 vertex 0
    V0.row(1) << 1.11111, 0.75; // edge 0 vertex 1
    V0.row(2) << 1, 0.5;        // edge 1 vertex 0
    V0.row(3) << 1, 0.75;       // edge 1 vertex 1

    Eigen::MatrixXd V1 = V0;
    V1.row(0) << 0.888889, 0.5;  // edge 0 vertex 0
    V1.row(1) << 0.888889, 0.75; // edge 0 vertex 1

    Eigen::MatrixXi E(2, 2);
    E.row(0) << 1, 0;
    E.row(1) << 2, 3;

    CollisionMesh mesh(V0, E);

    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());

    test_broad_phase(mesh, V0, V1, broad_phase);
}

TEST_CASE("Broad Phase: 2D Mesh", "[ccd][broad_phase][2D]")
{
#if (defined(WIN32) || defined(_WIN32) || defined(__WIN32)) && !defined(NDEBUG)
    SKIP("'Broad Phase: 2D Mesh' test is skipped in debug mode");
#endif

    Eigen::MatrixXd tmp;
    REQUIRE(igl::readCSV((tests::DATA_DIR / "mesh-2D/V_t0.csv").string(), tmp));
    const Eigen::MatrixXd V0_full = tmp.leftCols(2);

    REQUIRE(igl::readCSV((tests::DATA_DIR / "mesh-2D/V_t1.csv").string(), tmp));
    const Eigen::MatrixXd V1_full = tmp.leftCols(2);

    Eigen::MatrixXi E;
    REQUIRE(igl::readCSV((tests::DATA_DIR / "mesh-2D/E.csv").string(), E));
    E.array() -= 1; // NOTE: Convert from OBJ format to index

    CollisionMesh mesh = CollisionMesh::build_from_full_mesh(V0_full, E);

    const Eigen::MatrixXd V0 = mesh.vertices(V0_full);
    const Eigen::MatrixXd V1 = mesh.vertices(V1_full);

    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());

    test_broad_phase(mesh, V0, V1, broad_phase);
}

TEST_CASE(
    "Build collisions with codimensional points", "[broad_phase][collisions]")
{
#if (defined(WIN32) || defined(_WIN32) || defined(__WIN32)) && !defined(NDEBUG)
    SKIP(
        "'Build collisions with codimensional points' test is skipped in debug mode");
#endif

    const double dhat = 1e-3;
    Eigen::MatrixXd V_rest, V;
    igl::readDMAT(
        (tests::DATA_DIR / "codim-points/V_rest.dmat").string(), V_rest);
    igl::readDMAT((tests::DATA_DIR / "codim-points/V.dmat").string(), V);
    Eigen::MatrixXi E, F;
    igl::readDMAT((tests::DATA_DIR / "codim-points/E.dmat").string(), E);
    igl::readDMAT((tests::DATA_DIR / "codim-points/F.dmat").string(), F);

    CollisionMesh mesh(V_rest, E, F);
    CHECK(mesh.num_codim_vertices() > 0);

    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());

    CAPTURE(broad_phase->name());

    auto candidates = test_broad_phase(mesh, V, broad_phase, dhat);

    NormalCollisions collisions;
    collisions.build(*candidates, mesh, V, dhat);
    CHECK(collisions.size() != 0);
}

TEST_CASE("Compare BP against brute force", "[broad_phase]")
{
    using namespace ipc;

    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());

    Eigen::MatrixXd V0, U;
    Eigen::MatrixXi E, F;
    Eigen::VectorXi group_ids;

    SECTION("Simple")
    {
        V0.resize(4, 3);
        V0.row(0) << -1, -1, 0;
        V0.row(1) << 1, -1, 0;
        V0.row(2) << 0, 1, 1;
        V0.row(3) << 0, 1, -1;

        E.resize(2, 2);
        E.row(0) << 0, 1;
        E.row(1) << 2, 3;

        // SECTION("Without group ids") { }
        // SECTION("With group ids")
        // {
        //     group_ids.resize(4);
        //     group_ids << 0, 0, 1, 1;
        // }

        F.resize(0, 3);

        U = Eigen::MatrixXd::Zero(V0.rows(), V0.cols());
        U.col(1).head(2).setConstant(2);
        U.col(1).tail(2).setConstant(-2);
    }
    SECTION("Complex")
    {
        REQUIRE(tests::load_mesh("cube.ply", V0, E, F));
        U = Eigen::MatrixXd::Zero(V0.rows(), V0.cols());
        U.col(1).setOnes();
    }

    CollisionMesh mesh(V0, E, F);
    mesh.can_collide = [&group_ids](size_t vi, size_t vj) {
        return group_ids.size() == 0 || group_ids(vi) != group_ids(vj);
    };

    // double inflation_radius = 1e-2;

    for (int i = 0; i < 2; i++) {
        Eigen::MatrixXd V1 = V0 + U;

        test_broad_phase(mesh, V0, V1, broad_phase, false);

        U.setRandom();
        U *= 3;
    }
}

TEST_CASE("Cloth-Ball", "[ccd][broad_phase][cloth-ball][.]")
{
    Eigen::MatrixXd V0, V1;
    Eigen::MatrixXi E, F;

    REQUIRE(tests::load_mesh("cloth_ball92.ply", V0, E, F));
    REQUIRE(tests::load_mesh("cloth_ball93.ply", V1, E, F));

    CollisionMesh mesh(V0, E, F);

    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());

    test_broad_phase(
        mesh, V0, V1, broad_phase, true,
        (tests::DATA_DIR / "cloth_ball_bf_ccd_candidates.json").string());
}

TEST_CASE("Broad phase build from boxes", "[broad_phase]")
{
    using namespace ipc;

    AABBs boxes(100);
    for (int i = 0; i < boxes.size(); ++i) {
        boxes[i].min = Eigen::Array3d(i * 0.6, 0, 0);
        boxes[i].max = Eigen::Array3d(boxes[i].min.x() + 1.0, 0, 0);
        boxes[i].vertex_ids = { { i, -1, -1 } };
    }
    REQUIRE(boxes[0].intersects(boxes[1]));
    REQUIRE(!boxes[0].intersects(boxes[2]));

    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());
    broad_phase->build(boxes, Eigen::MatrixXi(), Eigen::MatrixXi(), /*dim=*/3);

    ipc::CandidateVector<VertexVertexCandidate> candidates;
    broad_phase->detect_vertex_vertex_candidates(candidates);

    CAPTURE(broad_phase->name());
    CHECK(candidates.size() == boxes.size() - 1);
}

TEST_CASE("Broad phase build with per-vertex inflation", "[broad_phase]")
{
    Eigen::MatrixXd V0, V1;
    Eigen::MatrixXi E, F;
    REQUIRE(tests::load_mesh("two-cubes-far.ply", V0, E, F));
    REQUIRE(tests::load_mesh("two-cubes-close.ply", V1, E, F));

    const bool swept = GENERATE(false, true);
    const auto broad_phase = GENERATE(tests::BroadPhaseGenerator::create());
    CAPTURE(broad_phase->name(), swept);

    constexpr double inflation_radius = 1e-3;
    Eigen::VectorXd vertex_inflation(V0.rows());
    for (int i = 0; i < V0.rows(); ++i) {
        vertex_inflation[i] = 0.25 * (i % 3);
    }

    const auto detect = [&]() {
        Candidates c;
        broad_phase->detect_collision_candidates(c, /*all_types=*/true);
        return c;
    };
    const auto build = [&](Eigen::ConstRef<Eigen::VectorXd> _inflation) {
        if (swept) {
            broad_phase->build(V0, V1, E, F, inflation_radius, _inflation);
        } else {
            broad_phase->build(V0, E, F, inflation_radius, _inflation);
        }
    };

    build(vertex_inflation);
    Candidates got = detect();

    // The same broad phase, built from the boxes the inflation describes.
    AABBs boxes;
    if (swept) {
        build_vertex_boxes(V0, V1, boxes, inflation_radius, vertex_inflation);
    } else {
        build_vertex_boxes(V0, boxes, inflation_radius, vertex_inflation);
    }
    broad_phase->build(boxes, E, F, /*dim=*/3);
    Candidates expected = detect();

    const auto sorted = [](auto _candidates) {
        std::sort(_candidates.begin(), _candidates.end());
        return _candidates;
    };
    CHECK(sorted(got.vv_candidates) == sorted(expected.vv_candidates));
    CHECK(sorted(got.ev_candidates) == sorted(expected.ev_candidates));
    CHECK(sorted(got.ee_candidates) == sorted(expected.ee_candidates));
    CHECK(sorted(got.fv_candidates) == sorted(expected.fv_candidates));
    CHECK(sorted(got.ef_candidates) == sorted(expected.ef_candidates));
    CHECK(sorted(got.ff_candidates) == sorted(expected.ff_candidates));

    // An empty per-vertex inflation is no extra inflation, and the extra
    // inflation above is large enough to find more pairs.
    build(Eigen::VectorXd());
    CHECK(detect().size() < got.size());
}

TEST_CASE("Create broad phase", "[broad_phase]")
{
    using ipc::BroadPhaseMethod;

    constexpr auto NUM_METHODS =
        static_cast<uint8_t>(BroadPhaseMethod::NUM_BROAD_PHASE_METHODS);
    for (uint8_t i = 0; i < NUM_METHODS; i++) {
        const auto method = static_cast<BroadPhaseMethod>(i);
        CAPTURE(i);
        bool available = true;
#ifndef IPC_TOOLKIT_WITH_CUDA
        available &= method != BroadPhaseMethod::SWEEP_AND_TINIEST_QUEUE
            && method != BroadPhaseMethod::LBVH_CUDA;
#endif
#ifndef IPC_TOOLKIT_WITH_SCALABLE_CCD
        available &= method != BroadPhaseMethod::SWEEP_AND_PRUNE
            && method != BroadPhaseMethod::SWEEP_AND_TINIEST_QUEUE;
#endif
        if (available) {
            CHECK(create_broad_phase(method));
        } else {
            CHECK_THROWS(create_broad_phase(method));
        }
    }

    // The sentinel is not a method.
    CHECK_THROWS(create_broad_phase(BroadPhaseMethod::NUM_BROAD_PHASE_METHODS));
}

TEST_CASE(
    "Broad phases without distance culling reject a distance filter",
    "[broad_phase][distance_filter]")
{
    std::vector<std::shared_ptr<BroadPhase>> broad_phases {
        std::make_shared<BruteForce>(),
        std::make_shared<HashGrid>(),
        std::make_shared<SpatialHash>(),
    };
#ifdef IPC_TOOLKIT_WITH_SCALABLE_CCD
    broad_phases.push_back(std::make_shared<SweepAndPrune>());
#endif
    const std::shared_ptr<BroadPhase> broad_phase =
        GENERATE_COPY(from_range(broad_phases));
    CAPTURE(broad_phase->name());

    // Two parallel triangles 0.05 apart.
    Eigen::MatrixXd vertices(6, 3);
    vertices << 0, 0, 0, 1, 0, 0, 0, 1, 0, //
        0, 0, 0.05, 1, 0, 0.05, 0, 1, 0.05;
    Eigen::MatrixXi faces(2, 3);
    faces << 0, 1, 2, 3, 4, 5;
    Eigen::MatrixXi edges;
    igl::edges(faces, edges);

    broad_phase->build(vertices, edges, faces, 0.1);
    const BroadPhase::DistanceFilter filter { 0.1 };

    CandidateVector<FaceVertexCandidate> fv;
    broad_phase->detect_face_vertex_candidates(fv);
    REQUIRE(!fv.empty());

    CandidateVector<VertexVertexCandidate> vv;
    CandidateVector<EdgeVertexCandidate> ev;
    CandidateVector<EdgeEdgeCandidate> ee;
    CHECK_THROWS_AS(
        broad_phase->detect_vertex_vertex_candidates(vv, filter),
        std::runtime_error);
    CHECK_THROWS_AS(
        broad_phase->detect_edge_vertex_candidates(ev, filter),
        std::runtime_error);
    CHECK_THROWS_AS(
        broad_phase->detect_edge_edge_candidates(ee, filter),
        std::runtime_error);
    CHECK_THROWS_AS(
        broad_phase->detect_face_vertex_candidates(fv, filter),
        std::runtime_error);

    Candidates candidates;
    CHECK_THROWS_AS(
        broad_phase->detect_collision_candidates(
            candidates, /*all_types=*/false, filter),
        std::runtime_error);
}
