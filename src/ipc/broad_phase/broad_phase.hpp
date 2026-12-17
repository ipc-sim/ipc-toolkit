#pragma once

#include <ipc/collision_mesh.hpp>
#include <ipc/broad_phase/aabb.hpp>
#include <ipc/candidates/candidate_vector.hpp>
#include <ipc/candidates/edge_edge.hpp>
#include <ipc/candidates/edge_face.hpp>
#include <ipc/candidates/edge_vertex.hpp>
#include <ipc/candidates/face_face.hpp>
#include <ipc/candidates/face_vertex.hpp>
#include <ipc/candidates/vertex_vertex.hpp>

#include <Eigen/Core>

#include <optional>
#include <string_view>

namespace ipc {

class Candidates; // Forward declaration

/// @brief Base class for broad phase collision detection methods.
class BroadPhase {
public:
    virtual ~BroadPhase() { clear(); }

    /// @brief Get the name of the broad phase method.
    /// @return The name of the broad phase method.
    virtual std::string name() const = 0;

    /// @brief Exact-distance culling for the distance-typed candidates.
    ///
    /// Pass one to detect_collision_candidates() or the per-type detect
    /// overloads to keep only the vertex-vertex, edge-vertex, edge-edge, and
    /// face-vertex pairs whose exact primitive distance is below
    /// (1 + margin) * dhat + dmin. A broad phase that supports it
    /// (ipc::LBVH and ipc::cuda::LBVH) tests the positions its last static
    /// build was given. Every other broad phase throws if it is given a
    /// filter. After a dynamic or prebuilt-AABBs build there is no single
    /// position per vertex to measure from, so both LBVH backends cull
    /// nothing and return the unfiltered candidates.
    /// Edge-face and face-face candidates have no cheap exact distance, so
    /// they take no filter.
    ///
    /// The AABB stage runs first, so the build's inflation_radius must be at
    /// least ((1 + margin) * dhat + dmin) / 2. Otherwise the boxes prune pairs
    /// the filter would keep.
    ///
    /// Don't filter a mesh with per-primitive thicknesses
    /// (CollisionMesh::set_thickness()): a pair stays active up to the sum of
    /// its thicknesses plus dhat, which is past the threshold.
    /// Candidates::build() skips the filter for such meshes and logs a warning.
    struct DistanceFilter {
        /// @brief The barrier activation distance (unsquared).
        double dhat;
        /// @brief Relative widening of the threshold: pairs within
        /// (1 + margin) * dhat + dmin are kept. Zero emits exactly the pairs
        /// the barrier needs; a positive value leaves headroom, e.g. so a
        /// candidate set can be reused across sub-steps whose motion is
        /// bounded.
        double margin = 0;
        /// @brief The minimum separation distance (the deprecated dmin of
        /// NormalCollisions::build): a pair is active while its distance is
        /// below dmin + dhat, so the culling threshold widens by it.
        double dmin = 0;

        /// @brief The culling threshold (1 + margin) * dhat + dmin.
        double threshold() const { return (1 + margin) * dhat + dmin; }

        /// @brief The squared culling threshold.
        double threshold_sq() const
        {
            const double thr = threshold();
            return thr * thr;
        }
    };

    /// @brief Build the broad phase for static collision detection.
    /// @param vertices Vertex positions
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    virtual void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius = 0);

    /// @brief Build the broad phase for continuous collision detection.
    /// @param vertices_t0 Starting vertices of the vertices.
    /// @param vertices_t1 Ending vertices of the vertices.
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    virtual void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius = 0);

    /// @brief Build the broad phase for static collision detection, inflating
    /// each vertex's box by its own amount on top of inflation_radius.
    ///
    /// An edge's or face's box is the union of its vertices' boxes, so a
    /// per-vertex amount covers per-primitive thickness. The default builds
    /// the vertex boxes on the host and calls build(vertex_boxes, ...); a
    /// broad phase that builds its boxes elsewhere (e.g., on the GPU)
    /// overrides it.
    ///
    /// @param vertices Vertex positions
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    /// @param vertex_inflation Extra inflation of each vertex's box, or empty
    ///                         for none.
    virtual void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius,
        Eigen::ConstRef<Eigen::VectorXd> vertex_inflation);

    /// @brief Build the broad phase for continuous collision detection,
    /// inflating each vertex's box by its own amount on top of
    /// inflation_radius.
    /// @see build(vertices, edges, faces, inflation_radius, vertex_inflation)
    /// @param vertices_t0 Starting vertices of the vertices.
    /// @param vertices_t1 Ending vertices of the vertices.
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    /// @param vertex_inflation Extra inflation of each vertex's box, or empty
    ///                         for none.
    virtual void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius,
        Eigen::ConstRef<Eigen::VectorXd> vertex_inflation);

    /// @brief Build the broad phase for collision detection.
    /// @param vertex_boxes AABBs for the vertices.
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param dim Dimension of the simulation (2D or 3D)
    virtual void build(
        const AABBs& vertex_boxes,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const uint8_t dim);

    /// @brief Clear any built data.
    virtual void clear();

    /// @brief Detect all collision candidates needed for a given dimensional simulation.
    /// @param candidates The detected collision candidates (cleared first).
    /// @param all_types Also detect the candidate types that only ESP contact
    ///                  needs (vertex-vertex, edge-vertex, edge-face, and
    ///                  face-face in 3D).
    /// @param distance_filter Optional exact-distance culling of the distance-typed candidates (see DistanceFilter).
    void detect_collision_candidates(
        Candidates& candidates,
        bool all_types = false,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const;

    /// @brief Find the candidate vertex-vertex collisions.
    /// @param[out] candidates The candidate vertex-vertex collisions (cleared first).
    /// @param distance_filter Optional exact-distance culling (see DistanceFilter). Throws if this broad phase cannot apply it.
    virtual void detect_vertex_vertex_candidates(
        CandidateVector<VertexVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const = 0;

    /// @brief Find the candidate edge-vertex collisions.
    /// @param[out] candidates The candidate edge-vertex collisions (cleared first).
    /// @param distance_filter Optional exact-distance culling (see DistanceFilter). Throws if this broad phase cannot apply it.
    virtual void detect_edge_vertex_candidates(
        CandidateVector<EdgeVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const = 0;

    /// @brief Find the candidate edge-edge collisions.
    /// @param[out] candidates The candidate edge-edge collisions (cleared first).
    /// @param distance_filter Optional exact-distance culling (see DistanceFilter). Throws if this broad phase cannot apply it.
    virtual void detect_edge_edge_candidates(
        CandidateVector<EdgeEdgeCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const = 0;

    /// @brief Find the candidate face-vertex collisions.
    /// @param[out] candidates The candidate face-vertex collisions (cleared first).
    /// @param distance_filter Optional exact-distance culling (see DistanceFilter). Throws if this broad phase cannot apply it.
    virtual void detect_face_vertex_candidates(
        CandidateVector<FaceVertexCandidate>& candidates,
        const std::optional<DistanceFilter>& distance_filter =
            std::nullopt) const = 0;

    /// @brief Find the candidate edge-face intersections.
    /// @param[out] candidates The candidate edge-face intersections (cleared first).
    virtual void detect_edge_face_candidates(
        CandidateVector<EdgeFaceCandidate>& candidates) const = 0;

    /// @brief Find the candidate face-face collisions.
    /// @param[out] candidates The candidate face-face collisions (cleared first).
    virtual void detect_face_face_candidates(
        CandidateVector<FaceFaceCandidate>& candidates) const = 0;

    /// @brief Filter for determining if two vertices can collide.
    CollisionFilter can_vertices_collide;

protected:
    /// @brief Throw if a detect method that cannot apply a distance filter was given one (see DistanceFilter).
    /// @param distance_filter The filter passed to the detect method.
    /// @param broad_phase_name Name of the broad phase, for the error message.
    static void reject_distance_filter(
        const std::optional<DistanceFilter>& distance_filter,
        std::string_view broad_phase_name);

    /// @brief Build the broad phase for collision detection.
    /// @note Assumes the vertex_boxes have been built.
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    virtual void build(
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces);

    /// @brief Compute the axis-aligned bounding box (AABB) of the mesh.
    /// @param[out] mesh_min Minimum corner of the mesh AABB.
    /// @param[out] mesh_max Maximum corner of the mesh AABB.
    void compute_mesh_aabb(
        Eigen::Ref<Eigen::Array3d> mesh_min,
        Eigen::Ref<Eigen::Array3d> mesh_max) const;

    virtual bool can_edge_vertex_collide(size_t ei, size_t vi) const;
    virtual bool can_edges_collide(size_t eai, size_t ebi) const;
    virtual bool can_face_vertex_collide(size_t fi, size_t vi) const;
    virtual bool can_edge_face_collide(size_t ei, size_t fi) const;
    virtual bool can_faces_collide(size_t fai, size_t fbi) const;

    /// @brief AABBs for the vertices.
    AABBs vertex_boxes;
    /// @brief AABBs for the edges.
    AABBs edge_boxes;
    /// @brief AABBs for the faces.
    AABBs face_boxes;

    /// @brief Dimension of the simulation for which the broad phase was built.
    uint8_t dim = 0;
};

} // namespace ipc
