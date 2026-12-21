// Validates the GPU-built LBVH (ipc::cuda::LBVH) against the CPU ipc::LBVH:
// ipc::cuda::LBVH builds the vertex/edge/face AABBs and BVHs entirely on the
// device. The copied-back trees must be structurally valid (every node
// reachable exactly once, every internal AABB the union of its children, leaf
// set = {0..n-1}) and must agree with the CPU build on node count and root
// AABB (an order-independent union of identically-inflated boxes). The
// detected candidate sets must be exactly equal.

#include <ipc/candidates/candidate_vector.hpp>
#include <ipc/config.hpp>

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <tests/config.hpp>
#include <tests/gpu_utils.hpp>
#include <tests/utils.hpp>
#include <tests/broad_phase/lbvh_validation.hpp>

#include <ipc/broad_phase/lbvh.hpp>
#include <ipc/broad_phase/cuda/lbvh.hpp>
#include <ipc/candidates/candidates.hpp>
#include <ipc/collisions/normal/normal_collisions.hpp>
#include <ipc/distance/edge_edge.hpp>
#include <ipc/distance/point_edge.hpp>
#include <ipc/distance/point_point.hpp>
#include <ipc/distance/point_triangle.hpp>

#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>

#include <igl/edges.h>
#include <igl/readCSV.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <array>
#include <functional>
#include <iterator>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

using namespace ipc;

namespace {

// On a simulated GPU (CI's PantheonSim runs kernels on the CPU) the cloth-ball
// meshes take minutes per test, so CI sets IPC_TOOLKIT_SIMULATED_GPU and we
// swap in smaller meshes. Real GPUs keep the full meshes. The single-mesh
// tests need a dense curved surface to find any pairs within dhat, which the
// two-cubes pair is too coarse for.
bool is_simulated_gpu()
{
    return std::getenv("IPC_TOOLKIT_SIMULATED_GPU") != nullptr;
}

std::string large_mesh()
{
    return is_simulated_gpu() ? "bunny.ply" : "cloth_ball92.ply";
}

std::string large_mesh_t0()
{
    return is_simulated_gpu() ? "two-cubes-far.ply" : "cloth_ball92.ply";
}

std::string large_mesh_t1()
{
    return is_simulated_gpu() ? "two-cubes-intersecting.ply"
                              : "cloth_ball93.ply";
}

// The GPU and CPU candidate sets are determined by the (bit-identical) box
// overlaps + the same can_*_collide predicate, independent of tree structure,
// so they must be exactly equal as sets.
template <typename Candidate>
void compare_candidates_exact(
    ipc::CandidateVector<Candidate> gpu, ipc::CandidateVector<Candidate> cpu)
{
    std::sort(gpu.begin(), gpu.end());
    std::sort(cpu.begin(), cpu.end());
    CHECK(gpu.size() == cpu.size());
    CHECK(gpu == cpu);
}

} // namespace

TEST_CASE("GPU LBVH build", "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    constexpr double inflation_radius = 1e-3;

    const std::string mesh = GENERATE("cube.ply", "bunny.ply");
    CAPTURE(mesh);

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(mesh, vertices, edges, faces));

    // GPU build (boxes + BVHs all on the device).
    cuda::LBVH gpu_lbvh;
    gpu_lbvh.build(vertices, edges, faces, inflation_radius);

    // CPU reference.
    LBVH cpu_lbvh;
    cpu_lbvh.build(vertices, edges, faces, inflation_radius);

    LBVH::Nodes nodes;
    LBVH::RightmostLeaves rightmost;

    SECTION("vertices")
    {
        gpu_lbvh.vertex_nodes_to_host(nodes, rightmost);
        tests::check_lbvh_nodes_match(nodes, cpu_lbvh.vertex_nodes());
    }
    SECTION("edges")
    {
        gpu_lbvh.edge_nodes_to_host(nodes, rightmost);
        tests::check_lbvh_nodes_match(nodes, cpu_lbvh.edge_nodes());
    }
    SECTION("faces")
    {
        gpu_lbvh.face_nodes_to_host(nodes, rightmost);
        tests::check_lbvh_nodes_match(nodes, cpu_lbvh.face_nodes());
    }

    // clear() empties the device trees.
    gpu_lbvh.clear();
    CHECK(gpu_lbvh.num_vertex_nodes() == 0);
    gpu_lbvh.vertex_nodes_to_host(nodes, rightmost);
    CHECK(nodes.empty());
}

// Per-vertex inflation is added on the device in the same order as the host's
// build_vertex_boxes(), so the trees match the CPU's node for node.
TEST_CASE(
    "GPU LBVH build with per-vertex inflation",
    "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices_t0, vertices_t1;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(large_mesh_t0(), vertices_t0, edges, faces));
    REQUIRE(tests::load_mesh(large_mesh_t1(), vertices_t1, edges, faces));

    constexpr double inflation_radius = 1e-3;
    Eigen::VectorXd vertex_inflation(vertices_t0.rows());
    for (int i = 0; i < vertices_t0.rows(); ++i) {
        vertex_inflation[i] = 1e-3 * (1 + i % 5);
    }

    cuda::LBVH gpu_lbvh;
    LBVH cpu_lbvh;
    if (GENERATE(false, true)) {
        gpu_lbvh.build(
            vertices_t0, vertices_t1, edges, faces, inflation_radius,
            vertex_inflation);
        cpu_lbvh.build(
            vertices_t0, vertices_t1, edges, faces, inflation_radius,
            vertex_inflation);
    } else {
        gpu_lbvh.build(
            vertices_t0, edges, faces, inflation_radius, vertex_inflation);
        cpu_lbvh.build(
            vertices_t0, edges, faces, inflation_radius, vertex_inflation);
    }

    LBVH::Nodes nodes;
    LBVH::RightmostLeaves rightmost;
    gpu_lbvh.vertex_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.vertex_nodes());
    gpu_lbvh.edge_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.edge_nodes());
    gpu_lbvh.face_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.face_nodes());

    ipc::CandidateVector<FaceVertexCandidate> gpu_c, cpu_c;
    gpu_lbvh.detect_face_vertex_candidates(gpu_c);
    cpu_lbvh.detect_face_vertex_candidates(cpu_c);
    compare_candidates_exact(gpu_c, cpu_c);
}

TEST_CASE("GPU LBVH detect candidates", "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    constexpr double inflation_radius = 0;

    std::string mesh_t0, mesh_t1;
    SECTION("Two cubes")
    {
        mesh_t0 = "two-cubes-far.ply";
        mesh_t1 = "two-cubes-intersecting.ply";
    }
    SECTION("Cloth-Ball")
    {
        mesh_t0 = large_mesh_t0();
        mesh_t1 = large_mesh_t1();
    }

    Eigen::MatrixXd vertices_t0, vertices_t1;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(mesh_t0, vertices_t0, edges, faces));
    REQUIRE(tests::load_mesh(mesh_t1, vertices_t1, edges, faces));

    cuda::LBVH gpu_lbvh;
    gpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, inflation_radius);

    LBVH cpu_lbvh;
    cpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, inflation_radius);

    {
        ipc::CandidateVector<VertexVertexCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_vertex_vertex_candidates(gpu_c);
        cpu_lbvh.detect_vertex_vertex_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<EdgeVertexCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_vertex_candidates(gpu_c);
        cpu_lbvh.detect_edge_vertex_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<EdgeEdgeCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_edge_candidates(gpu_c);
        cpu_lbvh.detect_edge_edge_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);

        // With the default (accept-all) filter the device-resident buffer is
        // already the exact set (no host trimming needed), and it holds the
        // same pairs the host variant materialized.
        const cuda::LBVH::DeviceCandidateView view =
            gpu_lbvh.detect_edge_edge_candidates_device();
        REQUIRE(view.size == cpu_c.size());
        std::vector<cuda::LBVH::CandidatePair> pairs(view.size);
        REQUIRE_CUDA(cudaMemcpy(
            pairs.data(), view.pairs,
            view.size * sizeof(cuda::LBVH::CandidatePair),
            cudaMemcpyDeviceToHost));
        ipc::CandidateVector<EdgeEdgeCandidate> view_c;
        for (size_t k = 0; k < view.size; ++k) {
            view_c.emplace_back(pairs[k].a, pairs[k].b);
        }
        compare_candidates_exact(view_c, cpu_c);

        // Like every BroadPhase, detection clears its output first: a second
        // call replaces the vector rather than doubling it.
        gpu_lbvh.detect_edge_edge_candidates(gpu_c);
        CHECK(gpu_c.size() == cpu_c.size());
    }
    {
        ipc::CandidateVector<FaceVertexCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_face_vertex_candidates(gpu_c);
        cpu_lbvh.detect_face_vertex_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<EdgeFaceCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_face_candidates(gpu_c);
        cpu_lbvh.detect_edge_face_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<FaceFaceCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_face_face_candidates(gpu_c);
        cpu_lbvh.detect_face_face_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
}

// Exercises the host-fallback path: a lambda vertex filter is not
// device-representable, so the device emits the connectivity-filtered
// superset and the host trims it. The result must still match the CPU exactly.
TEST_CASE(
    "GPU LBVH detect candidates (custom filter)",
    "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices_t0, vertices_t1;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh("two-cubes-far.ply", vertices_t0, edges, faces));
    REQUIRE(
        tests::load_mesh(
            "two-cubes-intersecting.ply", vertices_t1, edges, faces));

    // An arbitrary (not device-representable) filter -> host fallback.
    const auto filter = [](size_t a, size_t b) { return ((a + b) % 2) == 0; };

    cuda::LBVH gpu_lbvh;
    gpu_lbvh.can_vertices_collide = filter;
    gpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, 0);
    REQUIRE_FALSE(gpu_lbvh.can_vertices_collide.accepts_all());

    LBVH cpu_lbvh;
    cpu_lbvh.can_vertices_collide = filter;
    cpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, 0);

    {
        ipc::CandidateVector<EdgeEdgeCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_edge_candidates(gpu_c);
        cpu_lbvh.detect_edge_edge_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);

        // The device view is the connectivity-filtered superset the host
        // trimmed: never smaller than the exact set.
        CHECK(
            gpu_lbvh.detect_edge_edge_candidates_device().size >= cpu_c.size());
    }
    {
        ipc::CandidateVector<FaceVertexCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_face_vertex_candidates(gpu_c);
        cpu_lbvh.detect_face_vertex_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<EdgeFaceCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_face_candidates(gpu_c);
        cpu_lbvh.detect_edge_face_candidates(cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
    }
}

// 2D input has no faces; ipc::AABB zero-pads the unused z component without
// inflating it (see build_vertex_boxes_kernel in lbvh.cu), so this also
// exercises that padding path against the CPU's exact behavior.
TEST_CASE("GPU LBVH 2D build and detect", "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd tmp;
    REQUIRE(igl::readCSV((tests::DATA_DIR / "mesh-2D/V_t0.csv").string(), tmp));
    const Eigen::MatrixXd V0 = tmp.leftCols(2);
    REQUIRE(igl::readCSV((tests::DATA_DIR / "mesh-2D/V_t1.csv").string(), tmp));
    const Eigen::MatrixXd V1 = tmp.leftCols(2);
    Eigen::MatrixXi E;
    REQUIRE(igl::readCSV((tests::DATA_DIR / "mesh-2D/E.csv").string(), E));
    E.array() -= 1; // Convert from OBJ format to 0-indexed
    const Eigen::MatrixXi F(0, 3);

    constexpr double inflation_radius = 1e-3;

    cuda::LBVH gpu_lbvh;
    gpu_lbvh.build(V0, V1, E, F, inflation_radius);

    LBVH cpu_lbvh;
    cpu_lbvh.build(V0, V1, E, F, inflation_radius);

    // -- Build parity (structure + root AABB, same checks as the 3D case). --
    LBVH::Nodes nodes;
    LBVH::RightmostLeaves rightmost;
    gpu_lbvh.vertex_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.vertex_nodes());
    gpu_lbvh.edge_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.edge_nodes());
    CHECK(gpu_lbvh.num_face_nodes() == 0);

    // -- Detection parity (only edge-vertex is meaningful in 2D; mirrors
    //    BroadPhase::detect_collision_candidates's dim == 2 branch). --
    ipc::CandidateVector<EdgeVertexCandidate> gpu_c, cpu_c;
    gpu_lbvh.detect_edge_vertex_candidates(gpu_c);
    cpu_lbvh.detect_edge_vertex_candidates(cpu_c);
    compare_candidates_exact(gpu_c, cpu_c);
    CHECK(!gpu_c.empty());
}

// A BVH over a single primitive is one node, both root and leaf, and the
// shared descent takes a dedicated branch for such a TARGET. The CPU half of
// this scenario is checked against brute force in test_lbvh.cpp; here the
// device build -- which reaches the same branch through the same shared code
// but from a kernel -- must agree with the host on exactly these trees.
TEST_CASE("GPU LBVH single-primitive trees", "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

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

    cuda::LBVH gpu_lbvh;
    gpu_lbvh.build(vertices, edges, faces, inflation_radius);

    LBVH cpu_lbvh;
    cpu_lbvh.build(vertices, edges, faces, inflation_radius);

    // The branch under test is only reached if these really are single nodes.
    REQUIRE(gpu_lbvh.num_face_nodes() == 1);
    REQUIRE(gpu_lbvh.num_edge_nodes() == 1);
    REQUIRE(cpu_lbvh.face_nodes().size() == 1);
    REQUIRE(cpu_lbvh.edge_nodes().size() == 1);

    LBVH::Nodes nodes;
    LBVH::RightmostLeaves rightmost;
    gpu_lbvh.face_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.face_nodes());
    gpu_lbvh.edge_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.edge_nodes());

    {
        ipc::CandidateVector<FaceVertexCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_face_vertex_candidates(gpu_c);
        cpu_lbvh.detect_face_vertex_candidates(cpu_c);
        // Without this the checks would pass on an empty set, which is
        // exactly what a broken single-node branch would produce.
        REQUIRE(!cpu_c.empty());
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<EdgeFaceCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_face_candidates(gpu_c);
        cpu_lbvh.detect_edge_face_candidates(cpu_c);
        REQUIRE(!cpu_c.empty());
        compare_candidates_exact(gpu_c, cpu_c);
    }
    {
        ipc::CandidateVector<EdgeVertexCandidate> gpu_c, cpu_c;
        gpu_lbvh.detect_edge_vertex_candidates(gpu_c);
        cpu_lbvh.detect_edge_vertex_candidates(cpu_c);
        REQUIRE(!cpu_c.empty());
        compare_candidates_exact(gpu_c, cpu_c);
    }
}

// A planar mesh with no inflation makes the Morton normalization domain
// zero-width along z (see morton_domain_width_inv()). The device build must
// take the same guarded path as the host and produce the same trees.
TEST_CASE("GPU LBVH degenerate domain", "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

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

    cuda::LBVH gpu_lbvh;
    gpu_lbvh.build(vertices, edges, faces, /*inflation_radius=*/0);

    LBVH cpu_lbvh;
    cpu_lbvh.build(vertices, edges, faces, 0);

    LBVH::Nodes nodes;
    LBVH::RightmostLeaves rightmost;
    gpu_lbvh.vertex_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.vertex_nodes());
    gpu_lbvh.edge_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.edge_nodes());
    gpu_lbvh.face_nodes_to_host(nodes, rightmost);
    tests::check_lbvh_nodes_match(nodes, cpu_lbvh.face_nodes());

    ipc::CandidateVector<EdgeEdgeCandidate> gpu_c, cpu_c;
    gpu_lbvh.detect_edge_edge_candidates(gpu_c);
    cpu_lbvh.detect_edge_edge_candidates(cpu_c);
    REQUIRE(!cpu_c.empty());
    compare_candidates_exact(gpu_c, cpu_c);
}

// The moved-from object must stay usable: it is cleared, not left with a null
// implementation.
TEST_CASE("GPU LBVH move", "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh("cube.ply", vertices, edges, faces));

    cuda::LBVH a;
    a.build(vertices, edges, faces, 1e-3);
    const size_t num_nodes = a.num_face_nodes();
    REQUIRE(num_nodes > 1);

    cuda::LBVH b(std::move(a));
    CHECK(b.num_face_nodes() == num_nodes);
    CHECK(a.num_face_nodes() == 0); // NOLINT(bugprone-use-after-move)

    ipc::CandidateVector<FaceFaceCandidate> candidates;
    a.detect_face_face_candidates(candidates); // cleared, not null
    CHECK(candidates.empty());

    a.build(vertices, edges, faces, 1e-3); // and rebuildable
    CHECK(a.num_face_nodes() == num_nodes);

    cuda::LBVH c;
    c = std::move(b);
    CHECK(c.num_face_nodes() == num_nodes);
    CHECK(b.num_face_nodes() == 0); // NOLINT(bugprone-use-after-move)
}

TEST_CASE(
    "GPU LBVH two-tree queries match the CPU queries against leaves",
    "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(large_mesh(), vertices, edges, faces));
    const index_t n = static_cast<index_t>(vertices.rows());

    // The other mesh is a shifted copy, so the two overlap throughout.
    const double diagonal =
        (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff()).norm();
    const Eigen::RowVector3d offset =
        0.01 * diagonal * Eigen::RowVector3d(1, -1, 0.5).normalized();
    const Eigen::MatrixXd other_vertices = vertices.rowwise() + offset;
    const double inflation_radius = 1e-3 * diagonal;

    // The filter sees one numbering: this mesh's vertices, then the other's.
    const cuda::LBVH::VertexOffsets offsets { 0, n };

    cuda::LBVH gpu_this, gpu_other;
    SECTION("No filter") { CHECK(gpu_this.filters_on_device()); }
    SECTION("Built-in filters, applied on the device")
    {
        Eigen::VectorXi labels(2 * n);
        for (index_t i = 0; i < 2 * n; ++i) {
            labels[i] = i % 7;
        }
        // Only this mesh's first half crosses the codimensional threshold.
        gpu_this.can_vertices_collide =
            make_vertex_patches_filter(labels) & make_codim_cross_filter(n / 2);
        CHECK(gpu_this.filters_on_device());
    }
    SECTION("A lambda filter, applied on the host")
    {
        gpu_this.can_vertices_collide = [](size_t vi, size_t vj) {
            return (vi + vj) % 2 == 1;
        };
        CHECK_FALSE(gpu_this.filters_on_device());
    }
    const CollisionFilter& filter = gpu_this.can_vertices_collide;

    gpu_this.build(vertices, edges, faces, inflation_radius);
    gpu_other.build(other_vertices, edges, faces, inflation_radius);

    // The CPU descends the same tree with leaves built from bit-identical
    // boxes, so both must find exactly the same pairs.
    LBVH cpu_this;
    cpu_this.build(vertices, edges, faces, inflation_radius);
    AABBs other_boxes;
    build_vertex_boxes(other_vertices, other_boxes, inflation_radius);
    LBVH::Leaves cpu_other;
    cpu_other.build(other_boxes, edges, faces);

    // A primitive's vertex ids in the filter's numbering.
    const auto ids_of = [&](int count, size_t prim, index_t id_offset) {
        std::vector<index_t> ids;
        for (int k = 0; k < count; ++k) {
            const index_t local = count == 1 ? index_t(prim)
                : count == 2                 ? edges(prim, k)
                                             : faces(prim, k);
            ids.push_back(local + id_offset);
        }
        return ids;
    };

    // We compare ordered (first id, second id) pairs, because vertex-vertex,
    // edge-edge, and face-face candidates compare as unordered pairs, and
    // here the two ids index different meshes.
    using Pairs = std::vector<std::pair<long, long>>;

    const auto check = [&](auto empty, int this_count, int other_count,
                           bool this_first, const auto& detect,
                           const auto& detect_device, const auto& detect_cpu,
                           const auto& to_pair) {
        using Candidates = decltype(empty);
        const auto pairs = [&](const Candidates& candidates) {
            Pairs out;
            for (const auto& c : candidates) {
                out.push_back(to_pair(c));
            }
            std::sort(out.begin(), out.end());
            return out;
        };
        // The CPU's filter is on primitive ids: keep a pair when any of its
        // vertex pairs passes the vertex filter.
        const std::function<bool(size_t, size_t)> cpu_filter = [&](size_t a,
                                                                   size_t b) {
            for (index_t vi : ids_of(this_count, this_first ? a : b, 0)) {
                for (index_t vj : ids_of(other_count, this_first ? b : a, n)) {
                    if (filter(vi, vj)) {
                        return true;
                    }
                }
            }
            return false;
        };

        Candidates gpu, cpu;
        detect(gpu);
        detect_cpu(cpu_filter, cpu);
        REQUIRE(!cpu.empty());
        CHECK(pairs(gpu) == pairs(cpu));

        // The device view is exact when the filter ran on the device, and
        // otherwise the unfiltered superset.
        const cuda::LBVH::DeviceCandidateView view = detect_device();
        std::vector<cuda::LBVH::CandidatePair> device_pairs(view.size);
        if (view.size > 0) {
            REQUIRE_CUDA(cudaMemcpy(
                device_pairs.data(), view.pairs,
                view.size * sizeof(cuda::LBVH::CandidatePair),
                cudaMemcpyDeviceToHost));
        }
        Candidates from_view;
        for (const cuda::LBVH::CandidatePair& p : device_pairs) {
            from_view.emplace_back(p.a, p.b);
        }
        if (gpu_this.filters_on_device()) {
            CHECK(pairs(from_view) == pairs(cpu));
        } else {
            const Pairs all = pairs(from_view), kept = pairs(cpu);
            CHECK(
                std::includes(
                    all.begin(), all.end(), kept.begin(), kept.end()));
        }
    };

    check(
        CandidateVector<VertexVertexCandidate>(), 1, 1, true,
        [&](auto& out) {
            gpu_this.detect_vertex_vertex_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_vertex_vertex_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_vertex_vertex_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.vertex0_id), long(c.vertex1_id));
        });
    check(
        CandidateVector<EdgeVertexCandidate>(), 2, 1, true,
        [&](auto& out) {
            gpu_this.detect_edge_vertex_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_edge_vertex_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_edge_vertex_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.edge_id), long(c.vertex_id));
        });
    check(
        CandidateVector<EdgeVertexCandidate>(), 1, 2, false,
        [&](auto& out) {
            gpu_this.detect_vertex_edge_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_vertex_edge_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_vertex_edge_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.edge_id), long(c.vertex_id));
        });
    check(
        CandidateVector<EdgeEdgeCandidate>(), 2, 2, true,
        [&](auto& out) {
            gpu_this.detect_edge_edge_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_edge_edge_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_edge_edge_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.edge0_id), long(c.edge1_id));
        });
    check(
        CandidateVector<FaceVertexCandidate>(), 3, 1, true,
        [&](auto& out) {
            gpu_this.detect_face_vertex_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_face_vertex_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_face_vertex_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.face_id), long(c.vertex_id));
        });
    check(
        CandidateVector<FaceVertexCandidate>(), 1, 3, false,
        [&](auto& out) {
            gpu_this.detect_vertex_face_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_vertex_face_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_vertex_face_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.face_id), long(c.vertex_id));
        });
    check(
        CandidateVector<EdgeFaceCandidate>(), 2, 3, true,
        [&](auto& out) {
            gpu_this.detect_edge_face_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_edge_face_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_edge_face_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.edge_id), long(c.face_id));
        });
    check(
        CandidateVector<EdgeFaceCandidate>(), 3, 2, false,
        [&](auto& out) {
            gpu_this.detect_face_edge_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_face_edge_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_face_edge_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.edge_id), long(c.face_id));
        });
    check(
        CandidateVector<FaceFaceCandidate>(), 3, 3, true,
        [&](auto& out) {
            gpu_this.detect_face_face_candidates(gpu_other, out, offsets);
        },
        [&] {
            return gpu_this.detect_face_face_candidates_device(
                gpu_other, offsets);
        },
        [&](const auto& f, auto& out) {
            cpu_this.detect_face_face_candidates(cpu_other, f, out);
        },
        [](const auto& c) {
            return std::make_pair(long(c.face0_id), long(c.face1_id));
        });
}

TEST_CASE(
    "GPU LBVH applies built-in collision filters on the device",
    "[broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices_t0, vertices_t1;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(large_mesh_t0(), vertices_t0, edges, faces));
    REQUIRE(tests::load_mesh(large_mesh_t1(), vertices_t1, edges, faces));
    const index_t n = static_cast<index_t>(vertices_t0.rows());

    const auto labels = [&](int modulus) {
        Eigen::VectorXi out(n);
        for (index_t i = 0; i < n; ++i) {
            out[i] = i % modulus;
        }
        return out;
    };

    CollisionFilter filter;
    bool expect_on_device = true;
    const int config = GENERATE(range(0, 4));
    switch (config) {
    case 0:
        filter = make_vertex_patches_filter(labels(5))
            & make_static_obstacle_filter(n / 2);
        break;
    case 1:
        filter = make_vertex_patches_filter(labels(3));
        break;
    case 2:
        filter =
            make_codim_cross_filter(n / 2) & make_static_obstacle_filter(n / 4);
        break;
    default:
        // More terms than the device holds fall back to the host, exactly.
        for (int k = 0; k < 5; ++k) {
            filter &= make_static_obstacle_filter(n / 2 + k);
        }
        expect_on_device = false;
        break;
    }
    CAPTURE(config);

    cuda::LBVH gpu_lbvh;
    LBVH cpu_lbvh;
    const auto set_filter = [&](const CollisionFilter& f) {
        gpu_lbvh.can_vertices_collide = f;
        cpu_lbvh.can_vertices_collide = f;
    };
    set_filter(filter);
    CHECK(gpu_lbvh.filters_on_device() == expect_on_device);

    gpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, 0);
    cpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, 0);

    size_t n_candidates = 0;
    const auto check = [&](auto empty, const auto& detect,
                           const auto& detect_device) {
        decltype(empty) gpu_c, cpu_c;
        detect(gpu_lbvh, gpu_c);
        detect(cpu_lbvh, cpu_c);
        compare_candidates_exact(gpu_c, cpu_c);
        n_candidates += cpu_c.size();

        // A filter run on the device leaves its view exact.
        if (expect_on_device) {
            CHECK(detect_device().size == cpu_c.size());
        }
    };
    const auto check_all = [&] {
        check(
            CandidateVector<VertexVertexCandidate>(),
            [](auto& bp, auto& out) {
                bp.detect_vertex_vertex_candidates(out);
            },
            [&] { return gpu_lbvh.detect_vertex_vertex_candidates_device(); });
        check(
            CandidateVector<EdgeVertexCandidate>(),
            [](auto& bp, auto& out) { bp.detect_edge_vertex_candidates(out); },
            [&] { return gpu_lbvh.detect_edge_vertex_candidates_device(); });
        check(
            CandidateVector<EdgeEdgeCandidate>(),
            [](auto& bp, auto& out) { bp.detect_edge_edge_candidates(out); },
            [&] { return gpu_lbvh.detect_edge_edge_candidates_device(); });
        check(
            CandidateVector<FaceVertexCandidate>(),
            [](auto& bp, auto& out) { bp.detect_face_vertex_candidates(out); },
            [&] { return gpu_lbvh.detect_face_vertex_candidates_device(); });
        check(
            CandidateVector<EdgeFaceCandidate>(),
            [](auto& bp, auto& out) { bp.detect_edge_face_candidates(out); },
            [&] { return gpu_lbvh.detect_edge_face_candidates_device(); });
        check(
            CandidateVector<FaceFaceCandidate>(),
            [](auto& bp, auto& out) { bp.detect_face_face_candidates(out); },
            [&] { return gpu_lbvh.detect_face_face_candidates_device(); });
    };

    check_all();
    // Guard against an exact match that holds only because both are empty.
    REQUIRE(n_candidates > 0);

    // Replacing the filter replaces what the device holds, including any
    // uploaded labels.
    set_filter(make_vertex_patches_filter(labels(7)));
    expect_on_device = true;
    check_all();
}

// ---------------------------------------------------------------------------
// Benchmarks. Hidden ([!benchmark]) and GPU-gated like every other case here,
// so a CUDA build without a device skips rather than fails them.

TEST_CASE(
    "Benchmark cuda::LBVH::detect_edge_edge_candidates",
    "[!benchmark][broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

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

    cuda::LBVH gpu_lbvh;
    gpu_lbvh.build(vertices_t0, vertices_t1, edges, faces, inflation_radius);
    // Warm up the CUDA context so the first sample is not skewed by lazy
    // context/allocation initialization.
    {
        ipc::CandidateVector<EdgeEdgeCandidate> warmup;
        gpu_lbvh.detect_edge_edge_candidates(warmup);
    }

    BENCHMARK("cuda::LBVH::detect_edge_edge_candidates")
    {
        ipc::CandidateVector<EdgeEdgeCandidate> ee_candidates;
        gpu_lbvh.detect_edge_edge_candidates(ee_candidates);
        return ee_candidates.size();
    };
}

TEST_CASE(
    "Benchmark cuda::LBVH::build", "[!benchmark][broad_phase][lbvh][cuda][gpu]")
{
    tests::skip_if_no_cuda_device();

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

        cuda::LBVH gpu_lbvh;
        // Warm up the CUDA context so the first sample is not skewed by lazy
        // context/allocation initialization.
        gpu_lbvh.build(
            vertices_t0, vertices_t1, edges, faces, inflation_radius);

        BENCHMARK("cuda::LBVH::build [" + scene + "]")
        {
            gpu_lbvh.build(
                vertices_t0, vertices_t1, edges, faces, inflation_radius);
            return gpu_lbvh.num_edge_nodes();
        };
    }
}

TEST_CASE(
    "GPU LBVH distance filter",
    "[broad_phase][lbvh][cuda][gpu][distance_filter]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(large_mesh(), vertices, edges, faces));

    const double diag =
        (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff()).norm();
    const double dhat = 1e-3 * diag;
    const double inflation_radius = dhat / 2;

    const double margin = GENERATE(0.0, 0.5);
    // The float screen's rounding error is absolute: measured from the
    // world origin it grows with the scene's position. A scene translated
    // by ~1e4 diagonals exposes a screen that is not pair-local.
    const double offset = GENERATE(0.0, 1e4);
    CAPTURE(margin, offset);
    vertices.array() += offset * diag;

    // Both backends with the same filter run the same ipc:: distance
    // functions in double, but compilers may contract a * b + c into an FMA
    // (nvcc does by default), so a pair within an ulp of the threshold can
    // land on either side on one backend only. The sets must therefore
    // match up to pairs whose exact distance sits within rounding noise of
    // the threshold.
    const double threshold = (1 + margin) * dhat;
    const double threshold_sq = threshold * threshold;
    const double contraction_tol = 64 * std::numeric_limits<double>::epsilon()
        * std::max(threshold_sq, (1 + offset) * diag * (1 + offset) * diag);

    const BroadPhase::DistanceFilter filter { dhat, margin };

    ipc::LBVH cpu;
    cpu.build(vertices, edges, faces, inflation_radius);

    ipc::cuda::LBVH gpu;
    gpu.build(vertices, edges, faces, inflation_radius);

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };

    const auto check_match = [&](auto cpu_set, auto gpu_set, auto distance_sq) {
        cpu_set = sorted(std::move(cpu_set));
        gpu_set = sorted(std::move(gpu_set));
        std::decay_t<decltype(cpu_set)> diff;
        std::set_symmetric_difference(
            cpu_set.begin(), cpu_set.end(), gpu_set.begin(), gpu_set.end(),
            std::back_inserter(diff));
        for (const auto& candidate : diff) {
            // Only pairs within contraction noise of the threshold may
            // differ between the backends.
            const double d = distance_sq(candidate);
            CAPTURE(d, threshold_sq, contraction_tol);
            REQUIRE(std::abs(d - threshold_sq) <= contraction_tol);
        }
    };

    CandidateVector<EdgeEdgeCandidate> cpu_ee, gpu_ee;
    cpu.detect_edge_edge_candidates(cpu_ee, filter);
    gpu.detect_edge_edge_candidates(gpu_ee, filter);
    REQUIRE(!cpu_ee.empty());
    check_match(cpu_ee, gpu_ee, [&](const EdgeEdgeCandidate& c) {
        return edge_edge_distance(
            vertices.row(edges(c.edge0_id, 0)),
            vertices.row(edges(c.edge0_id, 1)),
            vertices.row(edges(c.edge1_id, 0)),
            vertices.row(edges(c.edge1_id, 1)));
    });

    CandidateVector<FaceVertexCandidate> cpu_fv, gpu_fv;
    cpu.detect_face_vertex_candidates(cpu_fv, filter);
    gpu.detect_face_vertex_candidates(gpu_fv, filter);
    REQUIRE(!cpu_fv.empty());
    check_match(cpu_fv, gpu_fv, [&](const FaceVertexCandidate& c) {
        return point_triangle_distance(
            vertices.row(c.vertex_id), vertices.row(faces(c.face_id, 0)),
            vertices.row(faces(c.face_id, 1)),
            vertices.row(faces(c.face_id, 2)));
    });

    CandidateVector<EdgeVertexCandidate> cpu_ev, gpu_ev;
    cpu.detect_edge_vertex_candidates(cpu_ev, filter);
    gpu.detect_edge_vertex_candidates(gpu_ev, filter);
    check_match(cpu_ev, gpu_ev, [&](const EdgeVertexCandidate& c) {
        return point_edge_distance(
            vertices.row(c.vertex_id), vertices.row(edges(c.edge_id, 0)),
            vertices.row(edges(c.edge_id, 1)));
    });

    CandidateVector<VertexVertexCandidate> cpu_vv, gpu_vv;
    cpu.detect_vertex_vertex_candidates(cpu_vv, filter);
    gpu.detect_vertex_vertex_candidates(gpu_vv, filter);
    check_match(cpu_vv, gpu_vv, [&](const VertexVertexCandidate& c) {
        return point_point_distance(
            vertices.row(c.vertex0_id), vertices.row(c.vertex1_id));
    });

    // After a dynamic (two-position) build on the same object there is no one
    // position per vertex to measure from, so the filter culls nothing.
    Eigen::MatrixXd vertices_t1 = vertices;
    vertices_t1.col(1).array() += 1e-12; // distinct storage and values
    gpu.build(vertices, vertices_t1, edges, faces, inflation_radius);
    CandidateVector<EdgeEdgeCandidate> dyn_ee, dyn_ee_filtered;
    gpu.detect_edge_edge_candidates(dyn_ee);
    gpu.detect_edge_edge_candidates(dyn_ee_filtered, filter);
    CHECK(!dyn_ee.empty());
    CHECK(dyn_ee_filtered.size() == dyn_ee.size());
}

// Timing/compression numbers for the exact-distance candidate filter
// (BroadPhase::DistanceFilter). Hidden: run with
//   ipc_toolkit_tests "[lbvh_distance_filter_bench]"
TEST_CASE(
    "Benchmark LBVH distance filter",
    "[!benchmark][broad_phase][lbvh][cuda][gpu][lbvh_distance_filter_bench]")
{
    tests::skip_if_no_cuda_device();

    using Clock = std::chrono::high_resolution_clock;
    constexpr int SAMPLES = 10;

    const std::array<std::string, 6> scenes = {
        "cloth-funnel/227.ply",
        "armadillo-rollers/326.ply",
        "rod-twist/3036.ply",
        "cloth_ball92.ply",
        "n-body-simulation/balls16_18.ply",
        "puffer-ball/20.ply",
    };
    const double dhat_rel = GENERATE(1e-3, 1e-4);

    for (const auto& scene : scenes) {
        Eigen::MatrixXd vertices;
        Eigen::MatrixXi edges, faces;
        REQUIRE(tests::load_mesh(scene, vertices, edges, faces));

        const double dhat = dhat_rel
            * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
                  .norm();

        const auto time_detect =
            [&](auto& bp,
                const std::optional<BroadPhase::DistanceFilter>& filter) {
                CandidateVector<EdgeEdgeCandidate> ee;
                CandidateVector<FaceVertexCandidate> fv;
                bp.detect_edge_edge_candidates(ee, filter); // warm-up
                bp.detect_face_vertex_candidates(fv, filter);
                const auto t0 = Clock::now();
                for (int i = 0; i < SAMPLES; ++i) {
                    bp.detect_edge_edge_candidates(ee, filter);
                    bp.detect_face_vertex_candidates(fv, filter);
                }
                const auto t1 = Clock::now();
                return std::make_tuple(
                    std::chrono::duration<double, std::milli>(t1 - t0).count()
                        / SAMPLES,
                    ee.size(), fv.size());
            };

        const auto run =
            [&](auto& bp, const char* label,
                const std::optional<BroadPhase::DistanceFilter>& filter) {
                bp.build(vertices, edges, faces, dhat / 2);
                const auto [ms, n_ee, n_fv] = time_detect(bp, filter);
                printf(
                    "%-28s dhat=%.0e %-14s %9.3f ms  EE=%-9zu FV=%zu\n",
                    scene.c_str(), dhat_rel, label, ms, n_ee, n_fv);
            };

        const BroadPhase::DistanceFilter filter { dhat };
        ipc::LBVH cpu_plain, cpu_filtered;
        run(cpu_plain, "cpu", std::nullopt);
        run(cpu_filtered, "cpu+filter", filter);

        ipc::cuda::LBVH gpu_plain, gpu_filtered;
        run(gpu_plain, "gpu", std::nullopt);
        run(gpu_filtered, "gpu+filter", filter);

        // End-to-end: the narrow phase consumes the candidates, so the
        // filter's compression shows up as NormalCollisions::build time.
        const CollisionMesh mesh(vertices, edges, faces);
        const auto time_normal_build =
            [&](BroadPhase* bp, const char* label,
                const std::optional<BroadPhase::DistanceFilter>&
                    distance_filter) {
                NormalCollisions collisions;
                const auto build = [&]() {
                    if (distance_filter) {
                        collisions.build(mesh, vertices, *distance_filter, bp);
                    } else {
                        collisions.build(
                            mesh, vertices, dhat, std::nullopt, bp);
                    }
                };
                build(); // warm
                const auto t0 = Clock::now();
                for (int i = 0; i < SAMPLES; ++i) {
                    build();
                }
                const auto t1 = Clock::now();
                printf(
                    "%-28s dhat=%.0e %-14s %9.3f ms  collisions=%zu\n",
                    scene.c_str(), dhat_rel, label,
                    std::chrono::duration<double, std::milli>(t1 - t0).count()
                        / SAMPLES,
                    collisions.size());
            };
        time_normal_build(&gpu_plain, "e2e gpu", std::nullopt);
        time_normal_build(&gpu_filtered, "e2e gpu+filter", filter);
        fflush(stdout);
    }
}

// Candidates::build reaches cuda::LBVH through the per-vertex inflation
// build, which must still leave the positions the device cull measures from.
TEST_CASE(
    "GPU LBVH distance filter through Candidates::build",
    "[broad_phase][lbvh][cuda][gpu][distance_filter]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(large_mesh(), vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();

    CollisionMesh mesh(vertices, edges, faces);

    ipc::cuda::LBVH plain, filtered;
    Candidates plain_candidates, filtered_candidates;
    plain_candidates.build(mesh, vertices, dhat / 2, &plain);
    filtered_candidates.build(
        mesh, vertices, dhat / 2, &filtered, /*all_types=*/false,
        BroadPhase::DistanceFilter { dhat });

    CHECK(
        filtered_candidates.ee_candidates.size()
        < plain_candidates.ee_candidates.size());
    CHECK(
        filtered_candidates.fv_candidates.size()
        < plain_candidates.fv_candidates.size());
}

// The CUDA mirror of "LBVH distance filter ignores thickness meshes" in
// test_lbvh.cpp: Candidates::build drops the filter for thickness meshes, so
// the filtered output must be the plain AABB set, not a culled one.
TEST_CASE(
    "GPU LBVH distance filter ignores thickness meshes",
    "[broad_phase][lbvh][cuda][gpu][distance_filter]")
{
    tests::skip_if_no_cuda_device();

    Eigen::MatrixXd vertices;
    Eigen::MatrixXi edges, faces;
    REQUIRE(tests::load_mesh(large_mesh(), vertices, edges, faces));

    const double dhat = 1e-3
        * (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
              .norm();

    CollisionMesh mesh(vertices, edges, faces);
    mesh.set_vertex_thickness(
        Eigen::VectorXd::Constant(mesh.num_vertices(), dhat));

    ipc::cuda::LBVH plain, filtered;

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

// The CUDA mirror of "LBVH distance filter 2D" in test_lbvh.cpp: both
// backends pad z = 0 for the 2D candidate types (VV, EV, EE), so the
// filtered sets must match.
TEST_CASE(
    "GPU LBVH distance filter 2D",
    "[broad_phase][lbvh][cuda][gpu][distance_filter]")
{
    tests::skip_if_no_cuda_device();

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

    const BroadPhase::DistanceFilter filter { dhat };
    ipc::LBVH cpu;
    cpu.build(vertices, edges, faces, dhat / 2);
    ipc::cuda::LBVH gpu;
    gpu.build(vertices, edges, faces, dhat / 2);

    const auto sorted = [](auto candidates) {
        std::sort(candidates.begin(), candidates.end());
        return candidates;
    };

    CandidateVector<VertexVertexCandidate> cpu_vv, gpu_vv;
    cpu.detect_vertex_vertex_candidates(cpu_vv, filter);
    gpu.detect_vertex_vertex_candidates(gpu_vv, filter);
    REQUIRE(!cpu_vv.empty());
    REQUIRE(sorted(cpu_vv) == sorted(gpu_vv));

    CandidateVector<EdgeVertexCandidate> cpu_ev, gpu_ev;
    cpu.detect_edge_vertex_candidates(cpu_ev, filter);
    gpu.detect_edge_vertex_candidates(gpu_ev, filter);
    REQUIRE(!cpu_ev.empty());
    REQUIRE(sorted(cpu_ev) == sorted(gpu_ev));

    CandidateVector<EdgeEdgeCandidate> cpu_ee, gpu_ee;
    cpu.detect_edge_edge_candidates(cpu_ee, filter);
    gpu.detect_edge_edge_candidates(gpu_ee, filter);
    REQUIRE(!cpu_ee.empty());
    REQUIRE(sorted(cpu_ee) == sorted(gpu_ee));
}

#endif // IPC_TOOLKIT_WITH_CUDA
