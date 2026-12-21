#pragma once

#include <ipc/config.hpp>

#ifdef IPC_TOOLKIT_WITH_SCALABLE_CCD

#include <ipc/broad_phase/broad_phase.hpp>
#include <ipc/candidates/candidate_vector.hpp>

namespace ipc {

/// @brief Sweep and Prune broad phase collision detection.
class SweepAndPrune : public BroadPhase {
public:
    SweepAndPrune();
    ~SweepAndPrune();

    /// @brief Get the name of the broad phase method.
    /// @return The name of the broad phase method.
    std::string name() const override { return "SweepAndPrune"; }

    using BroadPhase::build;

    /// @brief Build the broad phase for static collision detection.
    /// @param vertices Vertex positions
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        double inflation_radius = 0) override;

    /// @brief Build the broad phase for continuous collision detection.
    /// @param vertices_t0 Starting vertex positions
    /// @param vertices_t1 Ending vertex positions
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        double inflation_radius = 0) override;

    /// @brief Build the broad phase from precomputed AABBs.
    /// @param vertex_boxes Precomputed vertex AABBs
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param dim Dimension of the simulation (2D or 3D)
    void build(
        const AABBs& vertex_boxes,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const uint8_t dim) override;

    /// @brief Clear any built data.
    void clear() override;

    /// @brief Find the candidate vertex-vertex collisions.
    /// @param[out] candidates The candidate vertex-vertex collisions.
    /// @param distance_filter Must be empty: this broad phase has no exact-distance culling, so it throws if one is given.
    void detect_vertex_vertex_candidates(
        CandidateVector<VertexVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate edge-vertex collisions.
    /// @param[out] candidates The candidate edge-vertex collisions.
    /// @param distance_filter Must be empty: this broad phase has no exact-distance culling, so it throws if one is given.
    void detect_edge_vertex_candidates(
        CandidateVector<EdgeVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate edge-edge collisions.
    /// @param[out] candidates The candidate edge-edge collisions.
    /// @param distance_filter Must be empty: this broad phase has no exact-distance culling, so it throws if one is given.
    void detect_edge_edge_candidates(
        CandidateVector<EdgeEdgeCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const override;

    /// @brief Find the candidate face-vertex collisions.
    /// @param[out] candidates The candidate face-vertex collisions.
    /// @param distance_filter Must be empty: this broad phase has no exact-distance culling, so it throws if one is given.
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

protected:
    bool can_edge_vertex_collide(size_t ei, size_t vi) const override;
    bool can_edges_collide(size_t eai, size_t ebi) const override;
    bool can_face_vertex_collide(size_t fi, size_t vi) const override;
    bool can_edge_face_collide(size_t ei, size_t fi) const override;
    bool can_faces_collide(size_t fai, size_t fbi) const override;

    // Pimpl pattern to hide scalable_ccd::AABB details
    struct Boxes;
    std::unique_ptr<Boxes> boxes;

    mutable int vv_sort_axis = 0;
    mutable int ev_sort_axis = 0;
    mutable int ee_sort_axis = 0;
    mutable int fv_sort_axis = 0;
    mutable int ef_sort_axis = 0;
    mutable int ff_sort_axis = 0;
};

} // namespace ipc

#endif