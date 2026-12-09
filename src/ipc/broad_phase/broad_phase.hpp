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

namespace ipc {

class Candidates; // Forward declaration

/// @brief Base class for broad phase collision detection methods.
class BroadPhase {
public:
    virtual ~BroadPhase() { clear(); }

    /// @brief Get the name of the broad phase method.
    /// @return The name of the broad phase method.
    virtual std::string name() const = 0;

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
    void detect_collision_candidates(
        Candidates& candidates, bool all_types = false) const;

    /// @brief Find the candidate vertex-vertex collisions.
    /// @param[out] candidates The candidate vertex-vertex collisions (cleared first).
    virtual void detect_vertex_vertex_candidates(
        CandidateVector<VertexVertexCandidate>& candidates) const = 0;

    /// @brief Find the candidate edge-vertex collisions.
    /// @param[out] candidates The candidate edge-vertex collisions (cleared first).
    virtual void detect_edge_vertex_candidates(
        CandidateVector<EdgeVertexCandidate>& candidates) const = 0;

    /// @brief Find the candidate edge-edge collisions.
    /// @param[out] candidates The candidate edge-edge collisions (cleared first).
    virtual void detect_edge_edge_candidates(
        CandidateVector<EdgeEdgeCandidate>& candidates) const = 0;

    /// @brief Find the candidate face-vertex collisions.
    /// @param[out] candidates The candidate face-vertex collisions (cleared first).
    virtual void detect_face_vertex_candidates(
        CandidateVector<FaceVertexCandidate>& candidates) const = 0;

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

    /// @brief Cull candidates whose exact primitive distance is at least
    /// (1 + margin) * dhat + dmin.
    ///
    /// Opt-in and per build: when passed to the static
    /// build(vertices, edges, faces, inflation_radius, distance_filter)
    /// overload, a broad phase that supports it (ipc::LBVH and
    /// ipc::cuda::LBVH) replaces the AABB leaf test for the distance-typed
    /// candidates (VV, EV, EE, FV) with the exact primitive distance against
    /// the threshold, so the emitted set shrinks from the AABB-overlap
    /// superset to exactly the pairs within the barrier's support. EF and FF
    /// candidates (which have no cheap exact distance) are unaffected, and
    /// the dynamic two-position (t0, t1) and prebuilt-AABBs builds take no
    /// filter. The filter applies only to the build it is passed to; a later
    /// build without one is unfiltered.
    ///
    /// Any broad phase is free to ignore the filter: its output is required
    /// to contain every pair within the threshold, and the unfiltered AABB
    /// set already does.
    ///
    /// The caller must build with
    /// inflation_radius >= ((1 + margin) * dhat + dmin) / 2 (the
    /// NormalCollisions::build convention is (dhat + dmin) / 2), or the AABB
    /// stage can prune pairs the filter is entitled to keep.
    ///
    /// A mesh with per-primitive thicknesses (CollisionMesh::set_thickness())
    /// is never filtered: a pair's activation window there is the sum of its
    /// thicknesses plus dhat, so culling at the threshold would drop live
    /// pairs. Candidates::build routes such meshes through the
    /// prebuilt-AABBs build, to which the filter does not apply, leaving
    /// their output the plain -- and valid -- AABB superset.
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

        /// @brief The squared culling threshold
        /// ((1 + margin) * dhat + dmin)^2.
        double threshold_sq() const
        {
            const double thr = (1 + margin) * dhat + dmin;
            return thr * thr;
        }
    };

    /// @brief Build the broad phase for static collision detection with
    /// optional exact-distance candidate culling (see DistanceFilter).
    ///
    /// Equivalent to build(vertices, edges, faces, inflation_radius)
    /// followed by capturing the filter for this build: the backends that
    /// support the filter snapshot the positions and threshold here, so
    /// resetting or changing the filter afterwards cannot desynchronize
    /// build and detect.
    ///
    /// @param vertices Vertex positions
    /// @param edges Collision mesh edges
    /// @param faces Collision mesh faces
    /// @param inflation_radius Radius of inflation around all elements.
    /// @param distance_filter Optional exact-distance candidate culling.
    void build(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double inflation_radius,
        const std::optional<DistanceFilter>& distance_filter);

protected:
    /// @brief Capture a distance filter for the just-built static build.
    ///
    /// Called by the filtered static build overload after the virtual build
    /// completes. The default implementation ignores the filter (any broad
    /// phase is free to: the unfiltered output is already a valid
    /// superset). Overriders snapshot whatever they need (positions,
    /// threshold) so later changes to the filter cannot affect this build.
    ///
    /// @param vertices The positions the build was given.
    /// @param distance_filter The filter to capture.
    virtual void capture_distance_filter(
        Eigen::ConstRef<Eigen::MatrixXd> /*vertices*/,
        const DistanceFilter& /*distance_filter*/)
    {
        // Ignored by default; see DistanceFilter.
    }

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
