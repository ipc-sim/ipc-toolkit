#pragma once

#include <ipc/config.hpp>
#include <ipc/candidates/candidate_vector.hpp>

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <ipc/broad_phase/broad_phase.hpp>
#include <ipc/broad_phase/lbvh.hpp> // ipc::LBVH::Node / Nodes / RightmostLeaves

#include <memory>

namespace ipc::cuda {

/// @brief Where two LBVHs' vertices sit in the vertex ids
/// can_vertices_collide sees in a two-tree query: vertex v of this LBVH is
/// self + v, and vertex v of the other is other + v.
///
/// We define this outside LBVH because its members have default values, and
/// a nested struct's default values cannot be used in LBVH's own default
/// arguments (`offsets = {}`) before LBVH is complete. Use it as
/// LBVH::VertexOffsets.
struct LBVHVertexOffsets {
    index_t self = 0;  ///< The offset of this LBVH's vertex ids.
    index_t other = 0; ///< The offset of the other LBVH's vertex ids.
};

/// @brief GPU Linear Bounding Volume Hierarchy (LBVH) broad phase.
///
/// A first-class GPU counterpart to ipc::LBVH: it builds the vertex/edge/face
/// AABBs and their BVHs, and runs the traversal and mesh-connectivity
/// filtering, entirely on the device. Construction uses Morton codes + the
/// Apetrei [2014] single-pass bottom-up build and reuses the 32-byte
/// ipc::LBVH::Node layout, so the device tree can be copied back to the host
/// and validated against -- or traversed by -- the CPU code. The build, the
/// scalar descent, and the shared-vertex exclusion are the same
/// ipc::details functions ipc::LBVH runs; only the parallel launches, the
/// sort, and the atomics are CUDA's.
///
/// Detection runs the BVH descent (AABB overlap + triangular dedup) and the
/// connectivity (shared-vertex) exclusion on the device. The user vertex filter
/// (can_vertices_collide) runs on the device too when it is made of built-in
/// filters (see CollisionFilter::terms() and filters_on_device()); any other
/// filter is applied on the host while materializing the device-emitted
/// candidates. Either way the output matches the CPU ipc::LBVH exactly.
///
/// All device-side primitive and vertex ids are 32-bit, independent of
/// ipc::index_t: ipc::LBVH::Node stores its primitive id as an int32_t, which
/// already caps every LBVH at 2^31 - 1 primitives, and the connectivity and
/// candidate buffers use the same width so a downstream kernel reads one
/// consistent id type (see DeviceCandidateView).
///
/// The detect_*() methods are const, as the BroadPhase interface requires, but
/// share device buffers; concurrent calls on one object are serialized by an
/// internal mutex. Device memory is retained across clear() and build() (the
/// candidate buffers keep their high-water-mark capacity so a per-frame call
/// allocates nothing) and released by the destructor.
class LBVH : public ipc::BroadPhase {
public:
    LBVH();
    ~LBVH();

    /// @brief Move; the moved-from object is left cleared and usable.
    LBVH(LBVH&& other) noexcept;
    /// @brief Move-assign; the moved-from object is left cleared and usable.
    LBVH& operator=(LBVH&& other) noexcept;
    LBVH(const LBVH&) = delete;
    LBVH& operator=(const LBVH&) = delete;

    /// @brief One device-resident candidate: the two primitive ids.
    ///
    /// Laid out to match the host candidate types, which are two index_t in
    /// this order, so a candidate set can be copied to the host in one
    /// memcpy when index_t is 32 bits. The ids are int32_t, not index_t: see
    /// the class comment.
    struct CandidatePair {
        int32_t a; ///< The first primitive's id.
        int32_t b; ///< The second primitive's id.
    };

    /// @brief Non-owning view of device-resident candidate pairs (AoS).
    ///
    /// The pointer addresses device memory owned by this LBVH and stays valid
    /// until the next detect_*() or detect_*_device() call of the SAME
    /// candidate type (both variants share one buffer per type), or until
    /// clear(), build(), or destruction. The two-tree queries share a buffer
    /// of their own; see detect_vertex_vertex_candidates(const LBVH&, ...).
    struct DeviceCandidateView {
        const CandidatePair* pairs = nullptr; ///< Device pointer to the pairs.
        size_t size = 0;                      ///< Number of candidate pairs.
    };

    using VertexOffsets = LBVHVertexOffsets;

    /// @brief Get the name of the broad phase method.
    std::string name() const override { return "LBVH (CUDA)"; }

    using ipc::BroadPhase::build;

    /// @brief Build the broad phase for static collision detection.
    /// The vertex boxes and everything after them are built on the device.
    /// @param vertices Vertex positions (rowwise, |V| × 2 or |V| × 3).
    /// @param edges Collision mesh edges.
    /// @param faces Collision mesh faces.
    /// @param inflation_radius Radius of inflation around all elements.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius = 0) override;

    /// @brief Build the broad phase for continuous collision detection.
    /// The vertex boxes and everything after them are built on the device.
    /// @param vertices_t0 Starting vertex positions (rowwise).
    /// @param vertices_t1 Ending vertex positions (rowwise).
    /// @param edges Collision mesh edges.
    /// @param faces Collision mesh faces.
    /// @param inflation_radius Radius of inflation around all elements.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius = 0) override;

    /// @brief Build the broad phase for static collision detection, inflating
    /// each vertex's box by its own amount on top of inflation_radius.
    /// The vertex boxes and everything after them are built on the device.
    /// @param vertices Vertex positions (rowwise, |V| × 2 or |V| × 3).
    /// @param edges Collision mesh edges.
    /// @param faces Collision mesh faces.
    /// @param inflation_radius Radius of inflation around all elements.
    /// @param vertex_inflation Extra inflation of each vertex's box, or empty
    ///                         for none.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius,
        Eigen::ConstRef<Eigen::VectorXd> vertex_inflation) override;

    /// @brief Build the broad phase for continuous collision detection,
    /// inflating each vertex's box by its own amount on top of
    /// inflation_radius.
    /// The vertex boxes and everything after them are built on the device.
    /// @param vertices_t0 Starting vertex positions (rowwise).
    /// @param vertices_t1 Ending vertex positions (rowwise).
    /// @param edges Collision mesh edges.
    /// @param faces Collision mesh faces.
    /// @param inflation_radius Radius of inflation around all elements.
    /// @param vertex_inflation Extra inflation of each vertex's box, or empty
    ///                         for none.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius,
        Eigen::ConstRef<Eigen::VectorXd> vertex_inflation) override;

    // BroadPhase::build(const AABBs&, edges, faces, dim) is inherited: it
    // copies the boxes into BroadPhase::vertex_boxes and calls the protected
    // build(edges, faces) below, which uploads them.

    /// @brief Clear any built data. Device memory is retained for reuse.
    void clear() override;

    /// @brief Whether can_vertices_collide runs on the device, so the
    /// device candidate views are exact.
    /// @return True for the accept-all filter and for an intersection of at
    /// most four built-in filters (see CollisionFilter::terms()).
    bool filters_on_device() const;

    // ------------------------------------------------------------------
    // BroadPhase interface (host-materializing). The BVH descent (AABB overlap
    // + triangular dedup) and the mesh-connectivity (shared-vertex) exclusion
    // both run on the device, and so does the user vertex filter when
    // filters_on_device(); otherwise it is applied on the host (see
    // can_*_collide). The output matches the CPU ipc::LBVH exactly for any
    // filter. Like every BroadPhase, these clear the output vector first.
    // Each invalidates any DeviceCandidateView of the same type.

    void detect_vertex_vertex_candidates(
        CandidateVector<VertexVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;
    void detect_edge_vertex_candidates(
        CandidateVector<EdgeVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;
    void detect_edge_edge_candidates(
        CandidateVector<EdgeEdgeCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;
    void detect_face_vertex_candidates(
        CandidateVector<FaceVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;
    void detect_edge_face_candidates(
        CandidateVector<EdgeFaceCandidate>& candidates) const override;
    void detect_face_face_candidates(
        CandidateVector<FaceFaceCandidate>& candidates) const override;

    // ------------------------------------------------------------------
    // Device-resident candidate accessors (GPU-native pipeline). Each runs the
    // filtered traversal and returns a view of the pairs left on the device.
    // The distance-typed ones also take an optional
    // BroadPhase::DistanceFilter, with the same rules as the detect_*()
    // overloads. When filters_on_device() the view is the exact candidate set;
    // otherwise it is a connectivity-filtered superset the caller must trim
    // with the user vertex filter. See DeviceCandidateView for the view's
    // lifetime.

    DeviceCandidateView detect_vertex_vertex_candidates_device(
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const;
    DeviceCandidateView detect_edge_vertex_candidates_device(
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const;
    DeviceCandidateView detect_edge_edge_candidates_device(
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const;
    DeviceCandidateView detect_face_vertex_candidates_device(
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const;
    DeviceCandidateView detect_edge_face_candidates_device() const;
    DeviceCandidateView detect_face_face_candidates_device() const;

    // ------------------------------------------------------------------
    // Two-tree queries between this LBVH and another, the GPU counterparts of
    // ipc::LBVH's queries against LBVH::Leaves: the other LBVH's leaves
    // descend this LBVH's BVHs, so this should be the one with more
    // primitives. Candidate ids are each LBVH's local primitive ids, in the
    // order the candidate type lists them.
    //
    // This LBVH's can_vertices_collide filters the pairs, seeing each LBVH's
    // vertices shifted by its VertexOffsets, so both share one numbering
    // (e.g., a collision mesh whose obstacle vertices follow the dynamic
    // ones). It runs on the device when filters_on_device(), and otherwise on
    // the host versions' download; the device versions then return the
    // unfiltered pairs. No shared-vertex exclusion applies: the two LBVHs
    // hold different primitives, so they share no vertices.
    //
    // Every two-tree query on this LBVH writes the same buffer, so a device
    // view stays valid until the next two-tree query on this LBVH, or until
    // clear(), build(), or destruction of this LBVH. The other LBVH is only
    // read, so it must not be rebuilt during a call.

    /// @brief Candidates (vertex0_id ∈ this, vertex1_id ∈ other).
    void detect_vertex_vertex_candidates(
        const LBVH& other,
        CandidateVector<VertexVertexCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (edge_id ∈ this, vertex_id ∈ other).
    void detect_edge_vertex_candidates(
        const LBVH& other,
        CandidateVector<EdgeVertexCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (edge_id ∈ other, vertex_id ∈ this).
    void detect_vertex_edge_candidates(
        const LBVH& other,
        CandidateVector<EdgeVertexCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (edge0_id ∈ this, edge1_id ∈ other).
    void detect_edge_edge_candidates(
        const LBVH& other,
        CandidateVector<EdgeEdgeCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (face_id ∈ this, vertex_id ∈ other).
    void detect_face_vertex_candidates(
        const LBVH& other,
        CandidateVector<FaceVertexCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (face_id ∈ other, vertex_id ∈ this).
    void detect_vertex_face_candidates(
        const LBVH& other,
        CandidateVector<FaceVertexCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (edge_id ∈ this, face_id ∈ other).
    void detect_edge_face_candidates(
        const LBVH& other,
        CandidateVector<EdgeFaceCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (edge_id ∈ other, face_id ∈ this).
    void detect_face_edge_candidates(
        const LBVH& other,
        CandidateVector<EdgeFaceCandidate>& candidates,
        VertexOffsets offsets = {}) const;
    /// @brief Candidates (face0_id ∈ this, face1_id ∈ other).
    void detect_face_face_candidates(
        const LBVH& other,
        CandidateVector<FaceFaceCandidate>& candidates,
        VertexOffsets offsets = {}) const;

    DeviceCandidateView detect_vertex_vertex_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_edge_vertex_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_vertex_edge_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_edge_edge_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_face_vertex_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_vertex_face_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_edge_face_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_face_edge_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;
    DeviceCandidateView detect_face_face_candidates_device(
        const LBVH& other, VertexOffsets offsets = {}) const;

    // ------------------------------------------------------------------
    // Sizes (cheap; no device->host node copy).

    /// @brief Number of nodes in the vertex BVH (2 * n_leaves - 1, or 0).
    size_t num_vertex_nodes() const;
    /// @brief Number of nodes in the edge BVH (2 * n_leaves - 1, or 0).
    size_t num_edge_nodes() const;
    /// @brief Number of nodes in the face BVH (2 * n_leaves - 1, or 0).
    size_t num_face_nodes() const;

    // ------------------------------------------------------------------
    // Debug / validation: copy the device trees back to the host.

    /// @brief Copy the vertex BVH back to the host.
    void vertex_nodes_to_host(
        ipc::LBVH::Nodes& nodes,
        ipc::LBVH::RightmostLeaves& rightmost_leaves) const;
    /// @brief Copy the edge BVH back to the host.
    void edge_nodes_to_host(
        ipc::LBVH::Nodes& nodes,
        ipc::LBVH::RightmostLeaves& rightmost_leaves) const;
    /// @brief Copy the face BVH back to the host.
    void face_nodes_to_host(
        ipc::LBVH::Nodes& nodes,
        ipc::LBVH::RightmostLeaves& rightmost_leaves) const;

    // ------------------------------------------------------------------

    /// @brief Opaque implementation type (pimpl), keeping CUDA types out of
    /// this header. Defined in lbvh_impl.cuh for the ipc::cuda implementation
    /// files (.cu) only; it is not reachable through this interface and is
    /// not part of it. Declared here (rather than privately) only so that the
    /// implementation's file-local helpers can name it.
    struct Impl;

protected:
    /// @brief Build the device trees from BroadPhase::vertex_boxes.
    ///
    /// Reached through the inherited BroadPhase::build(const AABBs&, edges,
    /// faces, dim), which has copied the caller's boxes into vertex_boxes. The
    /// boxes are uploaded and then, as in ipc::LBVH, cleared from the host:
    /// the device trees make them redundant.
    ///
    /// @param edges Collision mesh edges.
    /// @param faces Collision mesh faces.
    void build(
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces) override;

    // Host-side collision filters, used to trim the device-emitted candidates
    // only when the user vertex filter cannot run on the device (the device
    // already excludes shared-vertex pairs). Mirror ipc::LBVH, backed by host
    // copies of the connectivity.
    bool can_edge_vertex_collide(size_t ei, size_t vi) const override;
    bool can_edges_collide(size_t eai, size_t ebi) const override;
    bool can_face_vertex_collide(size_t fi, size_t vi) const override;
    bool can_edge_face_collide(size_t ei, size_t fi) const override;
    bool can_faces_collide(size_t fai, size_t fbi) const override;

private:
    /// @brief The implementation, created on first use.
    ///
    /// A moved-from object hands its Impl over and is left with none; rather
    /// than guard every method against that, this re-seeds it on demand, so a
    /// moved-from object behaves exactly like a cleared one. Allocating here
    /// instead of in the move is what lets the move be noexcept. Mutable
    /// because the const detect_*() methods, which the BroadPhase interface
    /// requires, do use (and mutate) the device buffers; see the class comment.
    Impl& impl() const;

    mutable std::unique_ptr<Impl> m_impl; ///< See impl().
};

} // namespace ipc::cuda

#endif // IPC_TOOLKIT_WITH_CUDA
