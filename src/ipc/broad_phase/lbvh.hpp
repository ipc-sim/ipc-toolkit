#pragma once

#include <ipc/config.hpp> // for IPC_TOOLKIT_HOST_DEVICE
#include <ipc/broad_phase/broad_phase.hpp>
#include <ipc/candidates/candidate_vector.hpp>
#include <ipc/utils/default_init_allocator.hpp>

namespace ipc {

/// @brief Linear Bounding Volume Hierarchy (LBVH) broad phase collision detection.
class LBVH : public BroadPhase {
public:
    static constexpr index_t INVALID_ID = 0xFFFFFFFF;

    /// @brief Vertex positions kept for the distance filter. We store them
    /// row-major so a vertex's coordinates share a cache line when the
    /// filter gathers them; column-major measured 4-8% slower.
    using StaticPositions =
        Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor>;

    struct alignas(32) Node {
        static constexpr int32_t INVALID_POINTER = 0x0; // do not change

        /// @brief The min corner of the AABB
        Eigen::Array3f aabb_min;
        /// @brief The max corner of the AABB
        Eigen::Array3f aabb_max;

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"

        /// @cond DOXYGEN_SKIP
        // Union to overlap Leaf data and Internal Node data.
        // This compresses the Node size to 32 bytes (2 per cache line),
        // reducing cache misses during traversal.
        union {
            struct {
                /// @brief Pointer to the left child or INVALID_POINTER in case of leaf
                int32_t left;
                /// @brief Pointer to the right child or INVALID_POINTER in case of leaf
                int32_t right;
            };

            struct {
                /// @brief The primitive id (INVALID_ID <=> inner node)
                /// @note We use this to distinguish leaves from internal nodes to safely access the union.
                int32_t primitive_id;

                /// @brief Marker to indicate this is an inner node
                /// If is_inner == 0 then right = 0 which is INVALID_POINTER
                /// If is_inner != 0 then right = actual right pointer
                int32_t is_inner_marker;
            };
        };
        /// @endcond

#pragma GCC diagnostic pop

        // These are host/device so the CUDA broad phase (ipc::cuda::LBVH)
        // traverses the same node with the same predicates as the CPU one.

        /// @brief Check if this node is an inner node.
        IPC_TOOLKIT_HOST_DEVICE bool is_inner() const
        {
            return is_inner_marker;
        }

        /// @brief Check if this node is a leaf node.
        IPC_TOOLKIT_HOST_DEVICE bool is_leaf() const { return !is_inner(); }

        /// @brief Check if this node is valid.
        IPC_TOOLKIT_HOST_DEVICE bool is_valid() const
        {
            return is_inner()
                ? (left != INVALID_POINTER && right != INVALID_POINTER)
                : primitive_id >= 0;
        }

        /// @brief Check if this node's AABB intersects with another node's AABB.
        IPC_TOOLKIT_HOST_DEVICE bool intersects(const Node& other) const
        {
            return (aabb_min <= other.aabb_max).all()
                && (other.aabb_min <= aabb_max).all();
        }
    };

    struct MortonCodeElement {
        uint64_t morton_code; ///< Key for sorting
        size_t box_id;        ///< Pointer into boxes buffer
    };

    // Vectors with custom allocator to avoid initialization overhead
    using Nodes = std::vector<Node, DefaultInitAllocator<Node>>;
    using MortonCodeElements =
        std::vector<MortonCodeElement, DefaultInitAllocator<MortonCodeElement>>;

    /// @brief For each node, the index of the rightmost leaf reachable from it.
    /// Used to skip subtrees during triangular (self-collision) traversal.
    using RightmostLeaves = std::vector<int32_t, DefaultInitAllocator<int32_t>>;

    /// @brief Per-internal-node scratch for the bottom-up build.
    /// @tparam Counter The visitation counter's type: std::atomic<int> here,
    /// and a plain int for the device build in ipc::cuda::LBVH, where
    /// atomicAdd() supplies the atomicity.
    /// @see ipc::details::build_hierarchy_from_leaf
    template <typename Counter> struct ConstructionInfo {
        /// @brief Left range endpoint passed up by the left child.
        int left_range;
        /// @brief Right range endpoint passed up by the right child.
        int right_range;
        /// @brief Number of threads that arrived at this node.
        Counter visitation_count;
    };

private:
    using HostConstructionInfo = ConstructionInfo<std::atomic<int>>;

    using ConstructionInfos = std::vector<
        HostConstructionInfo,
        DefaultInitAllocator<HostConstructionInfo>>;

public:
    LBVH();
    ~LBVH();

    /// @brief Get the name of the broad phase method.
    /// @return The name of the broad phase method.
    std::string name() const override { return "LBVH"; }

    using BroadPhase::build;

    /// @brief Build the broad phase for static collision detection.
    ///
    /// We keep a copy of the positions so the distance-filtered detect
    /// overloads can test exact distances (see BroadPhase::DistanceFilter).
    /// @param vertices Vertex positions (rowwise).
    /// @param edges Collision mesh edges.
    /// @param faces Collision mesh faces.
    /// @param inflation_radius Radius of inflation around all elements.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius = 0) override;

    /// @brief Clear any built data.
    void clear() override;

    /// @brief Find the candidate vertex-vertex collisions.
    /// @param[out] candidates The candidate vertex-vertex collisions.
    /// @param distance_filter Keep only the pairs closer than its threshold (see BroadPhase::DistanceFilter). Culls nothing unless the last build was static.
    void detect_vertex_vertex_candidates(
        CandidateVector<VertexVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate edge-vertex collisions.
    /// @param[out] candidates The candidate edge-vertex collisions.
    /// @param distance_filter Keep only the pairs closer than its threshold (see BroadPhase::DistanceFilter). Culls nothing unless the last build was static.
    void detect_edge_vertex_candidates(
        CandidateVector<EdgeVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate edge-edge collisions.
    /// @param[out] candidates The candidate edge-edge collisions.
    /// @param distance_filter Keep only the pairs closer than its threshold (see BroadPhase::DistanceFilter). Culls nothing unless the last build was static.
    void detect_edge_edge_candidates(
        CandidateVector<EdgeEdgeCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate face-vertex collisions.
    /// @param[out] candidates The candidate face-vertex collisions.
    /// @param distance_filter Keep only the pairs closer than its threshold (see BroadPhase::DistanceFilter). Culls nothing unless the last build was static.
    void detect_face_vertex_candidates(
        CandidateVector<FaceVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate edge-face intersections.
    /// @param[out] candidates The candidate edge-face intersections.
    void detect_edge_face_candidates(
        CandidateVector<EdgeFaceCandidate>& candidates) const override;

    /// @brief Find the candidate face-face collisions.
    /// @param[out] candidates The candidate face-face collisions.
    void detect_face_face_candidates(
        CandidateVector<FaceFaceCandidate>& candidates) const override;

    /// @brief Find the primitives whose AABB is within a radius of a point.
    ///
    /// We test the built boxes against a box of half-width `radius` centered
    /// at `q`, so this is a broad phase only: callers still need an exact
    /// distance check. The tree is typically built with zero inflation so one
    /// build serves queries at any radius, since we apply the radius to the
    /// query box instead.
    /// @param q Query point (2D or 3D, matching the mesh).
    /// @param radius Half-width of the query box around q.
    /// @param[out] vertex_ids Ids of the nearby vertices.
    /// @param[out] edge_ids Ids of the nearby edges.
    /// @param[out] face_ids Ids of the nearby faces. Empty in 2D, where no
    ///        face tree is built.
    void query_point(
        Eigen::ConstRef<RowVectorMax3d> q,
        double radius,
        std::vector<index_t>& vertex_ids,
        std::vector<index_t>& edge_ids,
        std::vector<index_t>& face_ids) const;

    const Nodes& vertex_nodes() const { return vertex_bvh; }
    const Nodes& edge_nodes() const { return edge_bvh; }
    const Nodes& face_nodes() const { return face_bvh; }

    /// @brief The leaf nodes of an LBVH, without its hierarchy.
    ///
    /// A two-tree query descends only this LBVH's hierarchy and iterates the
    /// other side's leaves, so the other side never needs a hierarchy of its
    /// own. We use this to query a small, short-lived set of boxes (e.g., one
    /// body's swept boxes) against a prebuilt LBVH. Building a full LBVH for
    /// such a set costs Morton codes, a sort, and a bottom-up pass per tree,
    /// and for a handful of boxes that fixed cost dwarfs the query itself.
    ///
    /// The queries batch the leaves for SIMD in the order given, and a batch
    /// descends the hierarchy once for all its leaves, so leaves that are near
    /// each other in space should be near each other in order.
    struct Leaves {
        /// @brief One leaf per vertex box.
        Nodes vertices;
        /// @brief One leaf per edge, bounding its two vertex boxes.
        Nodes edges;
        /// @brief One leaf per face, bounding its three vertex boxes.
        Nodes faces;

        /// @brief Build the leaves from vertex boxes.
        ///
        /// Edge and face boxes are the unions of their vertices' boxes, as in
        /// LBVH::build.
        ///
        /// @param vertex_boxes The vertex boxes.
        /// @param edges The edges, as rows of vertex ids into vertex_boxes.
        /// @param faces The faces, as rows of vertex ids into vertex_boxes.
        void build(
            const AABBs& vertex_boxes,
            Eigen::ConstRef<Eigen::MatrixXi> edges,
            Eigen::ConstRef<Eigen::MatrixXi> faces);
    };

    // -------------------------------------------------------------------------
    // Two-tree queries between this LBVH and another set's leaves.
    // Candidate ids are each side's local primitive ids. The can_collide
    // callback receives ids in the same order as the emitted candidate.

    /// @brief Find candidate collisions between this BVH's vertices and another set's vertices.
    /// @param[in] other The other set's leaves, containing the second set of vertices.
    /// @param[in] can_collide Filter callback receiving (this_vertex_id, other_vertex_id).
    /// @param[out] candidates The candidates (vertex0_id ∈ this, vertex1_id ∈ other).
    void detect_vertex_vertex_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<VertexVertexCandidate>& candidates) const;

    /// @brief Find candidate collisions between this BVH's edges and another set's vertices.
    /// @param[in] other The other set's leaves, containing the vertices.
    /// @param[in] can_collide Filter callback receiving (this_edge_id, other_vertex_id).
    /// @param[out] candidates The candidates (edge_id ∈ this, vertex_id ∈ other).
    void detect_edge_vertex_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<EdgeVertexCandidate>& candidates) const;

    /// @brief Find candidate collisions between this BVH's vertices and another set's edges.
    /// @param[in] other The other set's leaves, containing the edges.
    /// @param[in] can_collide Filter callback receiving (other_edge_id, this_vertex_id).
    /// @param[out] candidates The candidates (edge_id ∈ other, vertex_id ∈ this).
    void detect_vertex_edge_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<EdgeVertexCandidate>& candidates) const;

    /// @brief Find candidate collisions between this BVH's edges and another set's edges.
    /// @param[in] other The other set's leaves, containing the second set of edges.
    /// @param[in] can_collide Filter callback receiving (this_edge_id, other_edge_id).
    /// @param[out] candidates The candidates (edge0_id ∈ this, edge1_id ∈ other).
    void detect_edge_edge_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<EdgeEdgeCandidate>& candidates) const;

    /// @brief Find candidate collisions between this BVH's faces and another set's vertices.
    /// @param[in] other The other set's leaves, containing the vertices.
    /// @param[in] can_collide Filter callback receiving (this_face_id, other_vertex_id).
    /// @param[out] candidates The candidates (face_id ∈ this, vertex_id ∈ other).
    void detect_face_vertex_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<FaceVertexCandidate>& candidates) const;

    /// @brief Find candidate collisions between this BVH's vertices and another set's faces.
    /// @param[in] other The other set's leaves, containing the faces.
    /// @param[in] can_collide Filter callback receiving (other_face_id, this_vertex_id).
    /// @param[out] candidates The candidates (face_id ∈ other, vertex_id ∈ this).
    void detect_vertex_face_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<FaceVertexCandidate>& candidates) const;

    /// @brief Find candidate intersections between this BVH's edges and another set's faces.
    /// @param[in] other The other set's leaves, containing the faces.
    /// @param[in] can_collide Filter callback receiving (this_edge_id, other_face_id).
    /// @param[out] candidates The candidates (edge_id ∈ this, face_id ∈ other).
    void detect_edge_face_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<EdgeFaceCandidate>& candidates) const;

    /// @brief Find candidate intersections between this BVH's faces and another set's edges.
    /// @param[in] other The other set's leaves, containing the edges.
    /// @param[in] can_collide Filter callback receiving (other_edge_id, this_face_id).
    /// @param[out] candidates The candidates (edge_id ∈ other, face_id ∈ this).
    void detect_face_edge_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<EdgeFaceCandidate>& candidates) const;

    /// @brief Find candidate collisions between this BVH's faces and another set's faces.
    /// @param[in] other The other set's leaves, containing the second set of faces.
    /// @param[in] can_collide Filter callback receiving (this_face_id, other_face_id).
    /// @param[out] candidates The candidates (face0_id ∈ this, face1_id ∈ other).
    void detect_face_face_candidates(
        const Leaves& other,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<FaceFaceCandidate>& candidates) const;
    // -------------------------------------------------------------------------

protected:
    /// @brief Build the broad phase for collision detection.
    /// @note Assumes the vertex_boxes have been built.
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    void build(
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces) override;

    /// @brief Initialize a LBVH from a set of boxes.
    /// @param[in] boxes Set of boxes to initialize the LBVH with.
    /// @param[out] lbvh The LBVH to initialize.
    /// @param[out] rightmost_leaves For each node, the rightmost leaf index reachable. Values are the leaf’s position in the Morton-sorted leaf array from [0, n) where n is the number of primitives.
    void init_bvh(
        const AABBs& boxes,
        Nodes& lbvh,
        RightmostLeaves& rightmost_leaves) const;

    /// @brief Detect candidate collisions between a LBVH and a sets of boxes.
    /// @tparam Candidate Type of candidate collision.
    /// @tparam SWAP_ORDER Whether to swap the order of box id with the LBVH id when adding to the candidates.
    /// @tparam TRIANGULAR Whether to consider (i, j) and (j, i) as the same.
    /// @param[in] source The LBVH to traverse.
    /// @param[in] target The LBVH to traverse.
    /// @param[in] rightmost_leaves The rightmost leaf indices for the target LBVH (used for self-collision skip).
    /// @param[in] can_collide Function to determine if two primitives can collide given their ids.
    /// @param[out] candidates The candidate collisions.
    template <
        typename Candidate,
        bool SWAP_ORDER = false,
        bool TRIANGULAR = false>
    static void detect_candidates(
        const Nodes& source,
        const Nodes& target,
        const RightmostLeaves& rightmost_leaves,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<Candidate>& candidates)
    {
        if (source.empty()) {
            return;
        }
        // An LBVH over n primitives stores its n - 1 internal nodes first and
        // its n leaves after them, so the leaves start at size / 2.
        const size_t leaf_offset = source.size() / 2;
        detect_candidates<Candidate, SWAP_ORDER, TRIANGULAR>(
            source.data() + leaf_offset, leaf_offset + 1, target,
            rightmost_leaves, can_collide, candidates);
    }

    /// @brief Detect candidate collisions between a set of leaves and a LBVH.
    /// @tparam Candidate Type of candidate collision.
    /// @tparam SWAP_ORDER Whether to swap the order of box id with the LBVH id when adding to the candidates.
    /// @tparam TRIANGULAR Whether to consider (i, j) and (j, i) as the same.
    /// @param[in] source_leaves The leaves to query with, contiguous in memory.
    /// @param[in] n_source_leaves The number of leaves.
    /// @param[in] target The LBVH to traverse.
    /// @param[in] rightmost_leaves The rightmost leaf indices for the target LBVH (used for self-collision skip).
    /// @param[in] can_collide Function to determine if two primitives can collide given their ids.
    /// @param[out] candidates The candidate collisions.
    template <
        typename Candidate,
        bool SWAP_ORDER = false,
        bool TRIANGULAR = false>
    static void detect_candidates(
        const Node* source_leaves,
        const size_t n_source_leaves,
        const Nodes& target,
        const RightmostLeaves& rightmost_leaves,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<Candidate>& candidates);

    /// @brief Detect candidate collisions between a single LBVH and itself.
    /// @tparam Candidate Type of candidate collision.
    /// @param[in] source_and_target The LBVH to traverse.
    /// @param[in] rightmost_leaves The rightmost leaf indices for the LBVH (used for self-collision skip).
    /// @param[in] can_collide Function to determine if two primitives can collide given their ids.
    /// @param[out] candidates The candidate collisions.
    template <typename Candidate>
    static void detect_candidates(
        const Nodes& source_and_target,
        const RightmostLeaves& rightmost_leaves,
        const std::function<bool(size_t, size_t)>& can_collide,
        CandidateVector<Candidate>& candidates)
    {
        detect_candidates<Candidate, false, true>(
            source_and_target, source_and_target, rightmost_leaves, can_collide,
            candidates);
    }

    // -------------------------------------------------------------------------
    // BroadPhase::*_boxes are cleared, so we have to override these methods to
    // not depend on them.
    bool has_vertices() const { return !vertex_bvh.empty(); }
    bool has_edges() const { return !edge_bvh.empty(); }
    bool has_faces() const { return !face_bvh.empty(); }
    bool can_edge_vertex_collide(size_t ei, size_t vi) const override;
    bool can_edges_collide(size_t eai, size_t ebi) const override;
    bool can_face_vertex_collide(size_t fi, size_t vi) const override;
    bool can_edge_face_collide(size_t ei, size_t fi) const override;
    bool can_faces_collide(size_t fai, size_t fbi) const override;
    // -------------------------------------------------------------------------

    /// @brief BVH containing the vertices.
    Nodes vertex_bvh;
    /// @brief Rightmost leaf indices for vertex BVH (used for self-collision skip).
    /// Values are from [0, n) where n is the number of primitives.
    /// Values are the leaf’s position in the Morton-sorted leaf array.
    RightmostLeaves vertex_rightmost_leaves;
    /// @brief BVH containing the edges.
    Nodes edge_bvh;
    /// @brief Rightmost leaf indices for edge BVH (used for self-collision skip).
    /// Values are from [0, n) where n is the number of primitives.
    /// Values are the leaf’s position in the Morton-sorted leaf array.
    RightmostLeaves edge_rightmost_leaves;
    /// @brief BVH containing the faces.
    Nodes face_bvh;
    /// @brief Rightmost leaf indices for face BVH (used for self-collision skip).
    /// Values are from [0, n) where n is the number of primitives.
    /// Values are the leaf’s position in the Morton-sorted leaf array.
    RightmostLeaves face_rightmost_leaves;

private:
    // Vectors with custom allocator to avoid initialization overhead
    using EdgeIndices = std::vector<
        std::array<index_t, 2>,
        DefaultInitAllocator<std::array<index_t, 2>>>;
    using FaceIndices = std::vector<
        std::array<index_t, 3>,
        DefaultInitAllocator<std::array<index_t, 3>>>;

    /// @brief Edge vertices in the original mesh order.
    EdgeIndices edge_vertex_ids;
    /// @brief Face vertices in the original mesh order.
    FaceIndices face_vertex_ids;

    /// @brief Vertex positions of the last static build (z = 0 in 2D), for the distance-filtered detects. Empty after any other build.
    StaticPositions static_positions;

    /// @brief Whether the last build left positions to measure the distance filter from. A dynamic or prebuilt-AABBs build has none, so a filter culls nothing.
    bool has_static_positions() const { return static_positions.rows() > 0; }

    /// @brief The axis-aligned bounding box of the entire mesh.
    struct {
        Eigen::Array3d min;
        Eigen::Array3d max;
    } mesh_aabb;
};

} // namespace ipc