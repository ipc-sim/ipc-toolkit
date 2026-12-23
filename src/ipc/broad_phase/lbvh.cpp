#include "lbvh.hpp"

#include <ipc/broad_phase/details/connectivity_filters.hpp>
#include <ipc/broad_phase/details/distance_cull.hpp>
#include <ipc/broad_phase/details/lbvh_build.hpp>
#include <ipc/broad_phase/details/lbvh_traverse.hpp>
#include <ipc/candidates/candidate_vector.hpp>
#include <ipc/math/morton.hpp>
#include <ipc/utils/logger.hpp>
#include <ipc/utils/merge_thread_local.hpp>
#include <ipc/utils/profiler.hpp>

#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <tbb/parallel_sort.h>

#ifdef IPC_TOOLKIT_WITH_SIMD
// We utilize SIMD registers to compare one node against multiple queries
// simultaneously, with the number of queries determined by
// xs::batch<float>::size.
#include <xsimd/xsimd.hpp>
namespace xs = xsimd;
#endif

#include <array>
#include <atomic>

using namespace std::placeholders;

namespace ipc {

LBVH::LBVH() : BroadPhase()
{
    static_assert(
        sizeof(LBVH::Node) == 32,
        "LBVH::Node size must be 32 bytes to fit 2 Nodes in a cache line");
}

LBVH::~LBVH() = default;

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces,
    const double inflation_radius)
{
    BroadPhase::build(vertices, edges, faces, inflation_radius);

    static_positions.resize(vertices.rows(), 3);
    static_positions.leftCols(vertices.cols()) = vertices;
    if (vertices.cols() == 2) {
        static_positions.col(2).setZero();
    }
}

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces)
{
    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::build");

    BroadPhase::build(edges, faces); // Build edge_boxes and face_boxes

    if (vertex_boxes.empty()) {
        return;
    }

    assert(dim == 2 || dim == 3);

    compute_mesh_aabb(mesh_aabb.min, mesh_aabb.max);

    init_bvh(vertex_boxes, vertex_bvh, vertex_rightmost_leaves);
    init_bvh(edge_boxes, edge_bvh, edge_rightmost_leaves);
    init_bvh(face_boxes, face_bvh, face_rightmost_leaves);

    // Copy edge and face vertex ids for access during traversal
    {
        IPC_TOOLKIT_PROFILE_BLOCK("copy_vertex_ids");

        edge_vertex_ids.resize(edges.rows());
        tbb::parallel_for(size_t(0), size_t(edges.rows()), [&](size_t i) {
            edge_vertex_ids[i][0] = static_cast<index_t>(edges(i, 0));
            edge_vertex_ids[i][1] = static_cast<index_t>(edges(i, 1));
        });

        face_vertex_ids.resize(faces.rows());
        tbb::parallel_for(size_t(0), size_t(faces.rows()), [&](size_t i) {
            face_vertex_ids[i][0] = static_cast<index_t>(faces(i, 0));
            face_vertex_ids[i][1] = static_cast<index_t>(faces(i, 1));
            face_vertex_ids[i][2] = static_cast<index_t>(faces(i, 2));
        });
    }

    // Clear parent data to save memory.
    // These are redundant after building the BVHs.
    vertex_boxes.clear();
    edge_boxes.clear();
    face_boxes.clear();
}

void LBVH::init_bvh(
    const AABBs& boxes, Nodes& lbvh, RightmostLeaves& rightmost_leaves) const
{
    if (boxes.empty()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::init_bvh");

    if (lbvh.size() != 2 * boxes.size() - 1) {
        IPC_TOOLKIT_PROFILE_BLOCK("resize_bvh");
        lbvh.resize(2 * boxes.size() - 1);
    }

    LBVH::MortonCodeElements morton_codes(boxes.size());
    {
        IPC_TOOLKIT_PROFILE_BLOCK("compute_morton_codes");

        const Eigen::Array3d mesh_width_inv =
            morton_domain_width_inv(mesh_aabb.min, mesh_aabb.max);
        tbb::parallel_for(size_t(0), boxes.size(), [&](size_t i) {
            const auto& box = boxes[i];

            morton_codes[i].morton_code = morton_code(
                0.5 * (box.min + box.max), mesh_aabb.min, mesh_width_inv, dim);
            morton_codes[i].box_id = i;
        });
    }

    {
        IPC_TOOLKIT_PROFILE_BLOCK("sort_morton_codes");
        tbb::parallel_sort(
            morton_codes.begin(), morton_codes.end(),
            [](const MortonCodeElement& a, const MortonCodeElement& b) {
                return a.morton_code < b.morton_code;
            });
    }

    assert(boxes.size() <= std::numeric_limits<int>::max());
    const int N_LEAVES = int(boxes.size());

    if (rightmost_leaves.size() != lbvh.size()) {
        rightmost_leaves.resize(lbvh.size());
    }

    LBVH::ConstructionInfos construction_infos(lbvh.size());
    {
        IPC_TOOLKIT_PROFILE_BLOCK("init_visitation_counts");
        tbb::parallel_for(size_t(0), lbvh.size(), [&](size_t i) {
            construction_infos[i].visitation_count.store(
                0, std::memory_order_relaxed);
        });
    }

    // Apetrei 2014: single bottom-up pass that simultaneously builds the
    // hierarchy and computes bounding boxes. See
    // ipc::details::build_hierarchy_from_leaf(), shared with the device build
    // in ipc::cuda::LBVH.
    std::atomic<int> root_idx(-1);
    {
        IPC_TOOLKIT_PROFILE_BLOCK("build_hierarchy_and_boxes");
        tbb::parallel_for(0, N_LEAVES, [&](int i) {
            const size_t box_id = morton_codes[i].box_id;
            details::init_leaf_node(
                i, N_LEAVES, box_id, boxes[box_id].min, boxes[box_id].max,
                lbvh.data(), rightmost_leaves.data());

            const int root = details::build_hierarchy_from_leaf(
                i, N_LEAVES, [&](int k) { return morton_codes[k].morton_code; },
                lbvh.data(), rightmost_leaves.data(), construction_infos.data(),
                // std::atomic's post-increment is sequentially consistent, so
                // it already orders this thread's writes before the arrival
                // and the arrival before its later reads.
                [](std::atomic<int>& count) { return count++; });

            if (root >= 0) {
                // Only one thread should ever reach the root.
                int expected = -1;
                [[maybe_unused]] const bool set =
                    root_idx.compare_exchange_strong(expected, root);
                assert(set);
            }
        });
    }

    // --- Move the root to index 0 so traversal can start there. ---
    // In the Apetrei layout the root's index equals the global split position,
    // which is generally != 0.
    const int root = root_idx.load();
    if (root > 0) {
        IPC_TOOLKIT_PROFILE_BLOCK("swap_root_to_zero");
        details::swap_root_to_zero(lbvh.data(), rightmost_leaves.data(), root);

        tbb::parallel_for(size_t(0), lbvh.size(), [&](size_t i) {
            details::patch_left_pointer(lbvh[i], root);
        });
    }
}

void LBVH::clear()
{
    BroadPhase::clear();
    // Clear BVH nodes
    vertex_bvh.clear();
    vertex_rightmost_leaves.clear();
    edge_bvh.clear();
    edge_rightmost_leaves.clear();
    face_bvh.clear();
    face_rightmost_leaves.clear();

    // Clear vertex IDs
    edge_vertex_ids.clear();
    face_vertex_ids.clear();

    static_positions.resize(0, 3);
}

namespace {
    template <typename Candidate, bool SWAP_ORDER>
    inline void attempt_add_candidate(
        const LBVH::Node& query,
        const LBVH::Node& node,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<Candidate>& candidates)
    {
        int i = query.primitive_id, j = node.primitive_id;
        if constexpr (SWAP_ORDER) {
            std::swap(i, j);
        }

        if (!can_collide(i, j)) {
            return;
        }

        candidates.emplace_back(i, j);
    }

    /// Scalar traversal: descend the target BVH for one query leaf and record
    /// every overlapping, filter-passing pair. The descent itself is
    /// ipc::details::traverse_lbvh(), shared with the SIMD traversal below and
    /// with ipc::cuda::LBVH; only the overlap test and the emission are ours.
    template <typename Candidate, bool SWAP_ORDER, bool TRIANGULAR>
    void traverse_lbvh(
        const LBVH::Node& query,
        const size_t query_leaf_idx,
        const LBVH::Nodes& lbvh,
        const LBVH::RightmostLeaves& rightmost_leaves,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<Candidate>& candidates)
    {
        details::traverse_lbvh<TRIANGULAR>(
            int(query_leaf_idx), lbvh.data(), int(lbvh.size()),
            rightmost_leaves.data(),
            [&](const LBVH::Node& node) { return node.intersects(query); },
            [&](const LBVH::Node& leaf, const int /*leaf_idx*/,
                const bool /*intersects*/) {
                attempt_add_candidate<Candidate, SWAP_ORDER>(
                    query, leaf, can_collide, candidates);
            });
    }

#ifdef IPC_TOOLKIT_WITH_SIMD
    /// SIMD traversal: descend the target BVH once for a batch of up to
    /// xs::batch<float>::size query leaves, testing every node against all of
    /// them at once. The descent is the same ipc::details::traverse_lbvh() as
    /// the scalar path; the overlap test returns a lane mask instead of a bool,
    /// and the emission fans a leaf out to the lanes that overlap it.
    template <typename Candidate, bool SWAP_ORDER, bool TRIANGULAR>
    void traverse_lbvh_simd(
        const LBVH::Node* queries,
        const size_t first_query_leaf_idx,
        const size_t n_queries,
        const LBVH::Nodes& lbvh,
        const LBVH::RightmostLeaves& rightmost_leaves,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<Candidate>& candidates)
    {
        using batch_t = xs::batch<float>;
        using mask_t = xs::batch_bool<float>;
        assert(n_queries >= 1 && n_queries <= batch_t::size);

        // Load queries into single registers
        auto make_simd = [&](auto F) -> batch_t {
            // 1. Create a buffer of the correct architecture-dependent size
            alignas(xs::default_arch::alignment())
                std::array<float, batch_t::size>
                    buffer {};

#ifdef __clang__
#pragma unroll
#elif defined(__GNUC__)
#pragma GCC unroll 16
#endif
            // 2. Fill the buffer, respecting the actual number of queries
            for (size_t i = 0; i < batch_t::size; ++i) {
                buffer[i] = (i < n_queries) ? F(static_cast<int>(i)) : 0.0f;
            }

            // 3. Load the buffer into the SIMD register
            return batch_t::load_aligned(buffer.data());
        };

        const auto q_min_x =
            make_simd([&](int k) { return queries[k].aabb_min.x(); });
        const auto q_min_y =
            make_simd([&](int k) { return queries[k].aabb_min.y(); });
        const auto q_min_z =
            make_simd([&](int k) { return queries[k].aabb_min.z(); });
        const auto q_max_x =
            make_simd([&](int k) { return queries[k].aabb_max.x(); });
        const auto q_max_y =
            make_simd([&](int k) { return queries[k].aabb_max.y(); });
        const auto q_max_z =
            make_simd([&](int k) { return queries[k].aabb_max.z(); });

        details::traverse_lbvh<TRIANGULAR>(
            int(first_query_leaf_idx), lbvh.data(), int(lbvh.size()),
            rightmost_leaves.data(),
            // Intersect all queries at once:
            // (node.min <= query.max) && (query.min <= node.max)
            [&](const LBVH::Node& node) -> mask_t {
                return (node.aabb_min.x() <= q_max_x)
                    & (node.aabb_min.y() <= q_max_y)
                    & (node.aabb_min.z() <= q_max_z)
                    & (q_min_x <= node.aabb_max.x())
                    & (q_min_y <= node.aabb_max.y())
                    & (q_min_z <= node.aabb_max.z());
            },
            [&](const LBVH::Node& leaf, const int leaf_idx,
                const mask_t& intersects) {
                for (size_t k = 0; k < n_queries; ++k) {
                    if constexpr (TRIANGULAR) {
                        // The shared descent skipped subtrees left of the
                        // batch's FIRST query; finish the check per lane.
                        if (rightmost_leaves[leaf_idx]
                            <= first_query_leaf_idx + k) {
                            continue;
                        }
                    }
                    if (intersects.get(k)) {
                        attempt_add_candidate<Candidate, SWAP_ORDER>(
                            queries[k], leaf, can_collide, candidates);
                    }
                }
            });
    }
#endif

    template <
        typename Candidate,
        bool SWAP_ORDER,
        bool TRIANGULAR,
        bool USE_SIMD = true>
    void independent_traversal(
        const LBVH::Node* source_leaves,
        const size_t n_source_leaves,
        const LBVH::Nodes& target,
        const LBVH::RightmostLeaves& rightmost_leaves,
        const std::function<bool(size_t, size_t)>& can_collide,
        tbb::enumerable_thread_specific<CandidateVector<Candidate>>& storage)
    {
#ifdef IPC_TOOLKIT_WITH_SIMD // Enable SIMD acceleration when available
        constexpr size_t SIMD_SIZE = USE_SIMD ? xs::batch<float>::size : 1;
        static_assert(
            64 % xs::batch<float>::size == 0, "GRAIN_SIZE must be an integer");
        constexpr size_t GRAIN_SIZE =
            USE_SIMD ? (64 / xs::batch<float>::size) : 1;
#else
        constexpr size_t SIMD_SIZE = 1;
        constexpr size_t GRAIN_SIZE = 1;
#endif

        const size_t n_tasks =
            n_source_leaves / SIMD_SIZE + (n_source_leaves % SIMD_SIZE != 0);

        tbb::parallel_for(
            tbb::blocked_range<size_t>(size_t(0), n_tasks, GRAIN_SIZE),
            [&](const tbb::blocked_range<size_t>& r) {
                auto& local_candidates = storage.local();
#ifdef IPC_TOOLKIT_WITH_SIMD
                const size_t actual_end = // Handle tail case
                    std::min(SIMD_SIZE * r.end(), n_source_leaves);
#endif
                for (size_t i = r.begin(); i < r.end(); ++i) {
                    const size_t idx = SIMD_SIZE * i;
#ifdef IPC_TOOLKIT_WITH_SIMD
                    if constexpr (USE_SIMD) {
                        assert(actual_end - idx >= 1);
                        traverse_lbvh_simd<Candidate, SWAP_ORDER, TRIANGULAR>(
                            source_leaves + idx, idx,
                            std::min(SIMD_SIZE, actual_end - idx), target,
                            rightmost_leaves, can_collide, local_candidates);
                    } else {
#endif
                        traverse_lbvh<Candidate, SWAP_ORDER, TRIANGULAR>(
                            source_leaves[idx], idx, target, rightmost_leaves,
                            can_collide, local_candidates);
#ifdef IPC_TOOLKIT_WITH_SIMD
                    }
#endif
                }
            });
    }
} // namespace

template <typename Candidate, bool SWAP_ORDER, bool TRIANGULAR>
void LBVH::detect_candidates(
    const Node* source_leaves,
    const size_t n_source_leaves,
    const Nodes& target,
    const RightmostLeaves& rightmost_leaves,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<Candidate>& candidates)
{
    if (n_source_leaves == 0 || target.empty()) {
        return;
    }

    tbb::enumerable_thread_specific<CandidateVector<Candidate>> storage;

    {
        IPC_TOOLKIT_PROFILE_BLOCK("traverse");
        independent_traversal<Candidate, SWAP_ORDER, TRIANGULAR>(
            source_leaves, n_source_leaves, target, rightmost_leaves,
            can_collide, storage);
    }

    {
        IPC_TOOLKIT_PROFILE_BLOCK("merge_thread_local_candidates");
        merge_thread_local_vectors(storage, candidates);
    }
}

namespace {
    /// Compose the exact-distance cull (see BroadPhase::DistanceFilter) into
    /// a can_collide predicate. GetA/GetB load the two primitives' vertex
    /// ids (NA and NB of them) from the pair's post-swap (i, j) ids.
    template <int NA, int NB, typename GetA, typename GetB>
    std::function<bool(size_t, size_t)> with_distance_cull(
        const std::function<bool(size_t, size_t)>& base,
        const double threshold_sq,
        const LBVH::StaticPositions& positions,
        const GetA get_a,
        const GetB get_b)
    {
        return [=, &positions](size_t i, size_t j) {
            if (!base(i, j)) {
                return false;
            }
            index_t a[NA];
            get_a(i, a);
            index_t b[NB];
            get_b(j, b);
            return details::primitive_distance_sq<NA, NB>(
                       a, b,
                       [&](const index_t v) {
                           return Eigen::Map<const Eigen::Vector3d>(
                               positions.row(v).data());
                       })
                < threshold_sq;
        };
    }
} // namespace

void LBVH::detect_vertex_vertex_candidates(
    CandidateVector<VertexVertexCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    candidates.clear();
    if (vertex_bvh.size() <= 1) { // Need at least 2 vertices for a collision
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_vertex_vertex_candidates");

    std::function<bool(size_t, size_t)> filter = can_vertices_collide;
    if (distance_filter.has_value() && has_static_positions()) {
        filter = with_distance_cull<1, 1>(
            filter, distance_filter->threshold_sq(), static_positions,
            [](size_t i, index_t(&a)[1]) { a[0] = index_t(i); },
            [](size_t j, index_t(&b)[1]) { b[0] = index_t(j); });
    }
    detect_candidates(vertex_bvh, vertex_rightmost_leaves, filter, candidates);
}

void LBVH::detect_edge_vertex_candidates(
    CandidateVector<EdgeVertexCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    candidates.clear();
    if (!has_edges() || !has_vertices()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_edge_vertex_candidates");

    // In 2D and for codimensional edge-vertex collisions, there are more
    // vertices than edges, so we want to iterate over the edges.
    std::function<bool(size_t, size_t)> filter =
        std::bind(&LBVH::can_edge_vertex_collide, this, _1, _2);
    if (distance_filter.has_value() && has_static_positions()) {
        filter = with_distance_cull<2, 1>(
            filter, distance_filter->threshold_sq(), static_positions,
            [this](size_t i, index_t(&a)[2]) {
                a[0] = edge_vertex_ids[i][0];
                a[1] = edge_vertex_ids[i][1];
            },
            [](size_t j, index_t(&b)[1]) { b[0] = index_t(j); });
    }
    detect_candidates(
        edge_bvh, vertex_bvh, vertex_rightmost_leaves, filter, candidates);
}

void LBVH::detect_edge_edge_candidates(
    CandidateVector<EdgeEdgeCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    candidates.clear();
    if (edge_bvh.size() <= 1) { // Need at least 2 edges for a collision
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_edge_edge_candidates");

    std::function<bool(size_t, size_t)> filter =
        std::bind(&LBVH::can_edges_collide, this, _1, _2);
    if (distance_filter.has_value() && has_static_positions()) {
        const auto get_edge = [this](size_t i, index_t(&a)[2]) {
            a[0] = edge_vertex_ids[i][0];
            a[1] = edge_vertex_ids[i][1];
        };
        filter = with_distance_cull<2, 2>(
            filter, distance_filter->threshold_sq(), static_positions, get_edge,
            get_edge);
    }
    detect_candidates(edge_bvh, edge_rightmost_leaves, filter, candidates);
}

void LBVH::detect_face_vertex_candidates(
    CandidateVector<FaceVertexCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    candidates.clear();
    if (!has_faces() || !has_vertices()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_face_vertex_candidates");

    // The ratio vertices:faces is 1:2, so we want to iterate over the vertices.
    std::function<bool(size_t, size_t)> filter =
        std::bind(&LBVH::can_face_vertex_collide, this, _1, _2);
    if (distance_filter.has_value() && has_static_positions()) {
        filter = with_distance_cull<3, 1>(
            filter, distance_filter->threshold_sq(), static_positions,
            [this](size_t i, index_t(&a)[3]) {
                a[0] = face_vertex_ids[i][0];
                a[1] = face_vertex_ids[i][1];
                a[2] = face_vertex_ids[i][2];
            },
            [](size_t j, index_t(&b)[1]) { b[0] = index_t(j); });
    }
    detect_candidates<FaceVertexCandidate, /*SWAP_ORDER=*/true>(
        vertex_bvh, face_bvh, face_rightmost_leaves, filter, candidates);
}

void LBVH::detect_edge_face_candidates(
    CandidateVector<EdgeFaceCandidate>& candidates) const
{
    candidates.clear();
    if (!has_edges() || !has_faces()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_edge_face_candidates");

    // The ratio edges:faces is 3:2, so we want to iterate over the faces.
    detect_candidates<EdgeFaceCandidate, /*SWAP_ORDER=*/true>(
        face_bvh, edge_bvh, edge_rightmost_leaves,
        std::bind(&LBVH::can_edge_face_collide, this, _1, _2), candidates);
}

void LBVH::detect_face_face_candidates(
    CandidateVector<FaceFaceCandidate>& candidates) const
{
    candidates.clear();
    if (face_bvh.size() <= 1) { // Need at least 2 faces for a collision
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_face_face_candidates");
    detect_candidates(
        face_bvh, face_rightmost_leaves,
        std::bind(&LBVH::can_faces_collide, this, _1, _2), candidates);
}

// ============================================================================
// Two-tree queries against leaves.
//
// The other set's leaves are the source (they are iterated) and this BVH is
// the target (its tree is traversed), so this BVH should be the one with
// more primitives to take advantage of the log(n) traversal. The
// rightmost_leaves argument is only used for triangular (self-collision)
// traversal, so an empty vector is passed here.

namespace {
    LBVH::Node make_leaf(
        const Eigen::Array3d& box_min,
        const Eigen::Array3d& box_max,
        const size_t primitive_id)
    {
        LBVH::Node leaf;
        details::set_inflated_aabb(box_min, box_max, leaf);
        leaf.primitive_id = static_cast<int32_t>(primitive_id);
        leaf.is_inner_marker = 0;
        return leaf;
    }
} // namespace

void LBVH::Leaves::build(
    const AABBs& vertex_boxes,
    Eigen::ConstRef<Eigen::MatrixXi> _edges,
    Eigen::ConstRef<Eigen::MatrixXi> _faces)
{
    vertices.resize(vertex_boxes.size());
    tbb::parallel_for(size_t(0), size_t(vertex_boxes.size()), [&](size_t i) {
        vertices[i] = make_leaf(vertex_boxes[i].min, vertex_boxes[i].max, i);
    });

    edges.resize(_edges.rows());
    tbb::parallel_for(size_t(0), size_t(_edges.rows()), [&](size_t i) {
        const AABB& a = vertex_boxes[_edges(i, 0)];
        const AABB& b = vertex_boxes[_edges(i, 1)];
        edges[i] = make_leaf(a.min.min(b.min), a.max.max(b.max), i);
    });

    faces.resize(_faces.rows());
    tbb::parallel_for(size_t(0), size_t(_faces.rows()), [&](size_t i) {
        const AABB& a = vertex_boxes[_faces(i, 0)];
        const AABB& b = vertex_boxes[_faces(i, 1)];
        const AABB& c = vertex_boxes[_faces(i, 2)];
        faces[i] = make_leaf(
            a.min.min(b.min).min(c.min), a.max.max(b.max).max(c.max), i);
    });
}

void LBVH::detect_vertex_vertex_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<VertexVertexCandidate>& candidates) const
{
    candidates.clear();
    if (!has_vertices()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_vertex_vertex_candidates(leaves)");

    detect_candidates<VertexVertexCandidate, /*SWAP_ORDER=*/true>(
        other.vertices.data(), other.vertices.size(), vertex_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_edge_vertex_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<EdgeVertexCandidate>& candidates) const
{
    candidates.clear();
    if (!has_edges()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_edge_vertex_candidates(leaves)");

    detect_candidates<EdgeVertexCandidate, /*SWAP_ORDER=*/true>(
        other.vertices.data(), other.vertices.size(), edge_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_vertex_edge_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<EdgeVertexCandidate>& candidates) const
{
    candidates.clear();
    if (!has_vertices()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_vertex_edge_candidates(leaves)");

    detect_candidates<EdgeVertexCandidate, /*SWAP_ORDER=*/false>(
        other.edges.data(), other.edges.size(), vertex_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_edge_edge_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<EdgeEdgeCandidate>& candidates) const
{
    candidates.clear();
    if (!has_edges()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_edge_edge_candidates(leaves)");

    detect_candidates<EdgeEdgeCandidate, /*SWAP_ORDER=*/true>(
        other.edges.data(), other.edges.size(), edge_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_face_vertex_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<FaceVertexCandidate>& candidates) const
{
    candidates.clear();
    if (!has_faces()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_face_vertex_candidates(leaves)");

    detect_candidates<FaceVertexCandidate, /*SWAP_ORDER=*/true>(
        other.vertices.data(), other.vertices.size(), face_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_vertex_face_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<FaceVertexCandidate>& candidates) const
{
    candidates.clear();
    if (!has_vertices()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_vertex_face_candidates(leaves)");

    detect_candidates<FaceVertexCandidate, /*SWAP_ORDER=*/false>(
        other.faces.data(), other.faces.size(), vertex_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_edge_face_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<EdgeFaceCandidate>& candidates) const
{
    candidates.clear();
    if (!has_edges()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_edge_face_candidates(leaves)");

    detect_candidates<EdgeFaceCandidate, /*swap_order=*/true>(
        other.faces.data(), other.faces.size(), edge_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_face_edge_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<EdgeFaceCandidate>& candidates) const
{
    candidates.clear();
    if (!has_faces()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_face_edge_candidates(leaves)");

    detect_candidates<EdgeFaceCandidate, /*swap_order=*/false>(
        other.edges.data(), other.edges.size(), face_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

void LBVH::detect_face_face_candidates(
    const Leaves& other,
    const std::function<bool(size_t, size_t)>& can_collide,
    CandidateVector<FaceFaceCandidate>& candidates) const
{
    candidates.clear();
    if (!has_faces()) {
        return;
    }

    IPC_TOOLKIT_PROFILE_BLOCK("LBVH::detect_face_face_candidates(leaves)");

    detect_candidates<FaceFaceCandidate, /*swap_order=*/true>(
        other.faces.data(), other.faces.size(), face_bvh,
        /*rightmost_leaves=*/ {}, can_collide, candidates);
}

// ============================================================================

bool LBVH::can_edge_vertex_collide(size_t ei, size_t vi) const
{
    assert(ei < edge_vertex_ids.size());
    const auto& [e0i, e1i] = edge_vertex_ids[ei];

    return details::can_edge_vertex_collide(e0i, e1i, vi, can_vertices_collide);
}

bool LBVH::can_edges_collide(size_t eai, size_t ebi) const
{
    assert(eai < edge_vertex_ids.size());
    const auto& [ea0i, ea1i] = edge_vertex_ids[eai];
    assert(ebi < edge_vertex_ids.size());
    const auto& [eb0i, eb1i] = edge_vertex_ids[ebi];

    return details::can_edges_collide(
        ea0i, ea1i, eb0i, eb1i, can_vertices_collide);
}

bool LBVH::can_face_vertex_collide(size_t fi, size_t vi) const
{
    assert(fi < face_vertex_ids.size());
    const auto& [f0i, f1i, f2i] = face_vertex_ids[fi];

    return details::can_face_vertex_collide(
        f0i, f1i, f2i, vi, can_vertices_collide);
}

bool LBVH::can_edge_face_collide(size_t ei, size_t fi) const
{
    assert(ei < edge_vertex_ids.size());
    const auto& [e0i, e1i] = edge_vertex_ids[ei];
    assert(fi < face_vertex_ids.size());
    const auto& [f0i, f1i, f2i] = face_vertex_ids[fi];

    return details::can_edge_face_collide(
        e0i, e1i, f0i, f1i, f2i, can_vertices_collide);
}

bool LBVH::can_faces_collide(size_t fai, size_t fbi) const
{
    assert(fai < face_vertex_ids.size());
    const auto& [fa0i, fa1i, fa2i] = face_vertex_ids[fai];
    assert(fbi < face_vertex_ids.size());
    const auto& [fb0i, fb1i, fb2i] = face_vertex_ids[fbi];

    return details::can_faces_collide(
        fa0i, fa1i, fa2i, fb0i, fb1i, fb2i, can_vertices_collide);
}

namespace {
    /// @brief Build a query node whose AABB is a cube of half-width `radius`
    /// centered at p, for use with LBVH::Node::intersects(). Only the AABB is
    /// meaningful.
    ///
    /// We pad a 2D point to (x, y, 0), which is what AABB does to 2D
    /// primitives (it zero-fills the unused component), so the query's z range
    /// [-radius, radius] straddles the tree's.
    LBVH::Node
    point_query_node(Eigen::ConstRef<RowVectorMax3d> p, const double radius)
    {
        Eigen::Array3d c = Eigen::Array3d::Zero();
        c.head(p.size()) = p.transpose().array();

        LBVH::Node n;
        n.aabb_min = (c - radius).cast<float>();
        n.aabb_max = (c + radius).cast<float>();
        n.primitive_id = -1;
        n.is_inner_marker = 0;
        return n;
    }

    /// @brief Collect the primitive ids of every leaf of one tree that
    /// intersects the query node. We reuse the descent of the pairwise
    /// queries, whose fixed-size stack is sized for the deepest tree a
    /// Morton-code build can produce and throws instead of overflowing.
    void query_tree(
        const LBVH::Nodes& bvh,
        const LBVH::Node& query,
        std::vector<index_t>& hits)
    {
        hits.clear();
        if (bvh.empty()) {
            return;
        }

        details::traverse_lbvh</*TRIANGULAR=*/false>(
            /*query_leaf_idx=*/-1, bvh.data(), static_cast<int>(bvh.size()),
            /*target_rightmost=*/nullptr,
            [&](const LBVH::Node& node) { return node.intersects(query); },
            [&](const LBVH::Node& leaf, int /*leaf_idx*/, bool /*mask*/) {
                hits.push_back(leaf.primitive_id);
            });
    }
} // namespace

void LBVH::query_point(
    Eigen::ConstRef<RowVectorMax3d> q,
    const double radius,
    std::vector<index_t>& vertex_ids,
    std::vector<index_t>& edge_ids,
    std::vector<index_t>& face_ids) const
{
    const Node query = point_query_node(q, radius);
    query_tree(vertex_bvh, query, vertex_ids);
    query_tree(edge_bvh, query, edge_ids);
    query_tree(face_bvh, query, face_ids);
}

} // namespace ipc
