#pragma once

#include <ipc/dynamics/rigid/rigid_body.hpp>

#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace ipc::affine {
struct Pose;
} // namespace ipc::affine

namespace ipc::rigid {

class RigidBodies : public CollisionMesh {
    RigidBodies() = delete;

public:
    /// @brief Construct a RigidBodies object from the given mesh data and rigid body information.
    /// @param rest_positions A matrix of vertex positions for all rigid bodies concatenated together.
    /// @param edges A matrix of edge indices for all rigid bodies concatenated together.
    /// @param faces A matrix of face indices for all rigid bodies concatenated together.
    /// @param body_vertex_starts A vector of start indices for the vertices of each rigid body in the concatenated rest_positions matrix.
    /// @param body_edge_starts A vector of start indices for the edges of each rigid body in the concatenated edges matrix.
    /// @param body_face_starts A vector of start indices for the faces of each rigid body in the concatenated faces matrix.
    /// @param densities A vector of densities for each rigid body.
    /// @param initial_poses A vector of initial poses for each rigid body.
    /// @param is_dof_fixed Optional per-body fixed-DOF flags (empty means all free).
    /// @param center_of_mass Optional per-body prescribed centers of mass, in each body's rest frame (empty, or an empty entry, means computed from the mesh; see RigidBody).
    RigidBodies(
        Eigen::ConstRef<Eigen::MatrixXd> rest_positions,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const std::vector<index_t>& body_vertex_starts,
        const std::vector<index_t>& body_edge_starts,
        const std::vector<index_t>& body_face_starts,
        const std::vector<double>& densities,
        std::vector<Pose>& initial_poses,
        const std::vector<VectorMax6b>& is_dof_fixed = {},
        const std::vector<std::optional<VectorMax3d>>& center_of_mass = {});

    /// @brief Build a RigidBodies object from a set of meshes, where each mesh corresponds to a rigid body.
    /// @param rest_positions A vector of vertex positions for each rigid body mesh.
    /// @param edges A vector of edge indices for each rigid body mesh.
    /// @param faces A vector of face indices for each rigid body mesh.
    /// @param densities A vector of densities for each rigid body mesh. A 3D mesh that is open or has no volume is weighed as a shell of thickness SHELL_THICKNESS.
    /// @param initial_poses A vector of initial poses for each rigid body mesh.
    /// @param convert_planes If true, any square mesh made of exactly two coplanar triangles will be converted to a plane.
    /// @param is_dof_fixed Optional per-body fixed-DOF flags (empty means all free).
    /// @param names Optional per-body names (empty means auto-generated). Plane
    ///        bodies are pruned from the names alongside the geometry, and any
    ///        empty or duplicate name is replaced with a unique default.
    /// @param center_of_mass Optional per-body prescribed centers of mass, in each mesh's rest frame (empty, or an empty entry, means computed from the mesh; see RigidBody).
    /// @return A shared pointer to the constructed RigidBodies object
    static std::shared_ptr<RigidBodies> build_from_meshes(
        const std::vector<Eigen::MatrixXd>& rest_positions,
        const std::vector<Eigen::MatrixXi>& edges,
        const std::vector<Eigen::MatrixXi>& faces,
        const std::vector<double>& densities,
        std::vector<Pose>& initial_poses,
        const bool convert_planes = false,
        const std::vector<VectorMax6b>& is_dof_fixed = {},
        const std::vector<std::string>& names = {},
        const std::vector<std::optional<VectorMax3d>>& center_of_mass = {});

    /// @brief Get the vertices of the collision mesh given the poses of each rigid body.
    /// @param poses A vector of poses for each rigid body.
    /// @return A matrix of vertex positions for the collision mesh.
    Eigen::MatrixXd vertices(const std::vector<Pose>& poses) const
    {
        assert(poses.size() == num_bodies());
        Eigen::MatrixXd V(num_vertices(), dim());
        for (size_t i = 0; i < num_bodies(); ++i) {
            const index_t start = body_vertex_starts[i];
            const index_t end = body_vertex_starts[i + 1];
            V.middleRows(start, end - start) = poses[i].transform_vertices(
                rest_positions().middleRows(
                    body_vertex_starts[i], end - start));
        }
        return V;
    }

    /// @brief Get the collision-mesh vertices given the affine pose of each
    ///        body (world = A x̄ + p), preserving any affine deformation.
    /// @note For affine bodies use this rather than projecting to a rigid pose,
    ///       which would discard the stretch/shear in A.
    /// @param poses A vector of affine poses for each body.
    /// @return A matrix of vertex positions for the collision mesh.
    Eigen::MatrixXd vertices(const std::vector<affine::Pose>& poses) const;

    /// @brief Get the vertices of the collision mesh given the full positions or poses.
    /// @param full_positions_or_poses A matrix of full positions (size: num_vertices() × dim()) or a matrix of full poses (size: num_bodies() × 1).
    /// @return A matrix of vertex positions for the collision mesh.
    Eigen::MatrixXd vertices(
        Eigen::ConstRef<Eigen::MatrixXd> full_positions_or_poses) const override
    {
        if (full_positions_or_poses.cols() == dim()) {
            assert(full_positions_or_poses.rows() == full_num_vertices());
            return CollisionMesh::vertices(full_positions_or_poses);
        } else {
            assert(full_positions_or_poses.cols() == 1);
            return vertices(Pose::to_poses(full_positions_or_poses, dim()));
        }
    }

    /// @brief Get the rigid body at index i.
    /// @param i Index of the rigid body.
    /// @return Reference to the rigid body at index i.
    RigidBody& operator[](size_t i) { return bodies[i]; }

    /// @brief Get the rigid body at index i.
    /// @param i Index of the rigid body.
    /// @return Const reference to the rigid body at index i.
    const RigidBody& operator[](size_t i) const { return bodies[i]; }

    /// @brief Get the number of rigid bodies in the system.
    /// @return Number of rigid bodies.
    size_t num_bodies() const { return bodies.size(); }

    /// @brief Get the name of the i-th rigid body.
    /// @note Names are unique; unnamed bodies default to "Body{i}".
    const std::string& body_name(size_t i) const { return m_body_names[i]; }

    /// @brief Look up a rigid body index by name.
    /// @param name The body name to look up.
    /// @return The body index, or std::nullopt if no body has that name.
    std::optional<size_t> body_index(const std::string& name) const
    {
        const auto it = m_name_to_index.find(name);
        if (it == m_name_to_index.end()) {
            return std::nullopt;
        }
        return it->second;
    }

    /// @brief Number of codimensional (in no edge) vertices of body i.
    size_t body_num_codim_vertices(size_t i) const
    {
        return m_body_num_codim_vertices[i];
    }

    /// @brief Number of codimensional (in no face) edges of body i.
    size_t body_num_codim_edges(size_t i) const
    {
        return m_body_num_codim_edges[i];
    }

    /// @brief Count the bodies of the given type.
    size_t count_type(const RigidBody::Type type) const
    {
        return std::count_if(
            bodies.begin(), bodies.end(),
            [type](const RigidBody& body) { return body.type() == type; });
    }

    /// @brief Get the number of vertices in the i-th rigid body mesh.
    /// @param i Index of the rigid body mesh.
    /// @return Number of vertices in the i-th rigid body mesh.
    size_t body_num_vertices(size_t i) const
    {
        return body_vertex_starts[i + 1] - body_vertex_starts[i];
    }

    /// @brief Get the number of edges in the i-th rigid body mesh.
    /// @param i Index of the rigid body mesh.
    /// @return Number of edges in the i-th rigid body mesh.
    size_t body_num_edges(size_t i) const
    {
        return body_edge_starts[i + 1] - body_edge_starts[i];
    }

    /// @brief Get the number of faces in the i-th rigid body mesh.
    /// @param i Index of the rigid body mesh.
    /// @return Number of faces in the i-th rigid body mesh.
    size_t body_num_faces(size_t i) const
    {
        return body_face_starts[i + 1] - body_face_starts[i];
    }

    /// @brief Get the vertices of the i-th rigid body mesh.
    /// @param i Index of the rigid body mesh.
    /// @return Vertices of the i-th rigid body mesh.
    auto body_rest_positions(size_t i) const
    {
        return rest_positions().middleRows(
            body_vertex_starts[i], body_num_vertices(i));
    }

    /// @brief Get the vertices of the i-th rigid body mesh.
    /// @param i Index of the rigid body mesh.
    /// @param pose Pose of the i-th rigid body.
    /// @return Vertices of the i-th rigid body mesh.
    Eigen::MatrixXd body_vertices(size_t i, const Pose& pose) const
    {
        return pose.transform_vertices(body_rest_positions(i));
    }

    /// @brief Get the edges of the i-th rigid body mesh.
    /// @note Returns indices in the local body vertex indexing.
    /// @param i Index of the rigid body mesh.
    /// @return Edges of the i-th rigid body mesh.
    Eigen::MatrixXi body_edges(size_t i) const
    {
        return edges()
                   .middleRows(body_edge_starts[i], body_num_edges(i))
                   .array()
            - body_vertex_starts[i];
    }

    /// @brief Get the faces of the i-th rigid body mesh.
    /// @note Returns indices in the local body vertex indexing.
    /// @param i Index of the rigid body mesh.
    /// @return Faces of the i-th rigid body mesh.
    Eigen::MatrixXi body_faces(size_t i) const
    {
        return faces()
                   .middleRows(body_face_starts[i], body_num_faces(i))
                   .array()
            - body_vertex_starts[i];
    }

    /// @brief Map a vector quantity on the collision mesh to the rigid degrees of freedom.
    /// This is useful for mapping gradients from the collision mesh to the
    /// rigid degrees of freedom (i.e., applies the chain-rule).
    /// @param poses Poses of the rigid bodies.
    /// @param g Vector quantity on the collision mesh with size equal to ndof().
    /// @return Vector quantity on the full mesh with size equal to full_ndof().
    Eigen::VectorXd to_rigid_dof(
        const std::vector<Pose>& poses,
        Eigen::ConstRef<Eigen::VectorXd> g) const;

    /// @brief Map a Hessian on the collision mesh to the rigid degrees of freedom.
    ///
    /// Applies the chain rule JᵀHJ plus the second-order term Σ g·d²V/dx² on
    /// the diagonal blocks. Only computes the per-body-pair blocks for body
    /// pairs that are actually coupled in H (plus the diagonal blocks).
    ///
    /// @param poses The poses of the rigid bodies.
    /// @param g Gradient on the collision mesh with size equal to ndof().
    /// @param H Hessian on the collision mesh with size equal to ndof() × ndof().
    /// @return Sparse Hessian on the rigid degrees of freedom.
    Eigen::SparseMatrix<double> to_rigid_dof(
        const std::vector<Pose>& poses,
        Eigen::ConstRef<Eigen::VectorXd> g,
        const Eigen::SparseMatrix<double>& H) const;

    /// @brief Get the start index of the i-th body's vertices in the collision mesh.
    index_t body_vertex_start(size_t i) const { return body_vertex_starts[i]; }

    /// @brief Get the start index of the i-th body's edges in the collision mesh.
    index_t body_edge_start(size_t i) const { return body_edge_starts[i]; }

    /// @brief Get the start index of the i-th body's faces in the collision mesh.
    index_t body_face_start(size_t i) const { return body_face_starts[i]; }

    /// @brief Get the body index for a given vertex index.
    index_t vertex_to_body(index_t vi) const
    {
        assert(vi >= 0 && vi < num_vertices());
        return body_containing_vertex(body_vertex_starts, vi);
    }

    /// @brief Make a list of body names unique, the same way bodies are named.
    ///
    /// Empty names become "Body{i}" and a repeated name gets a ".{i}" suffix,
    /// where i is the name's position in @p names.
    /// @param names The requested names.
    /// @return Unique names, aligned with @p names.
    static std::vector<std::string>
    make_unique_names(const std::vector<std::string>& names);

private:
    /// @brief The body containing vertex vi, given each body's first vertex.
    static index_t body_containing_vertex(
        const std::vector<index_t>& body_vertex_starts, const index_t vi)
    {
        // Find the first element GREATER than vi
        auto it = std::upper_bound(
            body_vertex_starts.begin(), body_vertex_starts.end(), vi);

        // The body index is (iterator distance - 1)
        // std::distance returns the number of elements from the start to 'it'
        return static_cast<index_t>(
                   std::distance(body_vertex_starts.begin(), it))
            - 1;
    }

    /// @brief Populate @ref m_body_names / @ref m_name_to_index (num_bodies()
    /// entries). Empty or missing names default to "Body{i}"; duplicates are
    /// disambiguated with a ".{i}" suffix so every name is unique.
    void assign_body_names(const std::vector<std::string>& names);

    /// @brief Rigid bodies in the system
    std::vector<RigidBody> bodies;

    // Start indices of vertices for each body
    std::vector<index_t> body_vertex_starts;
    std::vector<index_t> body_edge_starts;
    std::vector<index_t> body_face_starts;

    /// Per-body codimensional element counts (used to skip the codim
    /// broad-phase passes for surface-mesh body pairs).
    std::vector<size_t> m_body_num_codim_vertices;
    std::vector<size_t> m_body_num_codim_edges;

    /// Per-body names (aligned with @ref bodies); unique, defaulting to
    /// "Body{i}" for unnamed bodies. Populated by @ref build_from_meshes.
    std::vector<std::string> m_body_names;
    /// Reverse lookup from body name to index.
    std::unordered_map<std::string, size_t> m_name_to_index;
};

} // namespace ipc::rigid