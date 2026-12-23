#pragma once

#include <ipc/collision_filter.hpp>
#include <ipc/config.hpp>
#include <ipc/utils/eigen_ext.hpp>
#include <ipc/utils/logger.hpp>

namespace ipc {

/// @brief A class for encapsulating the transformation/selections needed to go from a volumetric FE mesh to a surface collision mesh.
class CollisionMesh {
public:
    /// @brief Construct a new Collision Mesh object.
    /// Collision Mesh objects are immutable, so use the other constructors.
    CollisionMesh() = default;

    /// @brief Virtual destructor for the Collision Mesh class.
    virtual ~CollisionMesh() = default;

    /// @brief Construct a new Collision Mesh object directly from the collision mesh vertices.
    /// @param rest_positions The vertices of the collision mesh at rest (|V| × dim).
    /// @param edges The edges of the collision mesh (|E| × 2).
    /// @param faces The faces of the collision mesh (|F| × 3).
    /// @param displacement_map The displacement mapping from displacements on the full mesh to the collision mesh.
    explicit CollisionMesh(
        Eigen::ConstRef<Eigen::MatrixXd> rest_positions,
        Eigen::ConstRef<Eigen::MatrixXi> edges = Eigen::MatrixXi(),
        Eigen::ConstRef<Eigen::MatrixXi> faces = Eigen::MatrixXi(),
        const Eigen::SparseMatrix<double>& displacement_map =
            Eigen::SparseMatrix<double>());

    /// @brief Construct a new Collision Mesh object from a full mesh vertices.
    /// @param include_vertex Vector of bools indicating whether each vertex should be included in the collision mesh.
    /// @param orient_vertex Vector of bools indicating whether each vertex is orientable.
    /// @param full_rest_positions The vertices of the full mesh at rest (|V| × dim).
    /// @param edges The edges of the collision mesh indexed into the full mesh vertices (|E| × 2).
    /// @param faces The faces of the collision mesh indexed into the full mesh vertices (|F| × 3).
    /// @param displacement_map The displacement mapping from displacements on the full mesh to the collision mesh.
    CollisionMesh(
        const std::vector<bool>& include_vertex,
        const std::vector<bool>& orient_vertex,
        Eigen::ConstRef<Eigen::MatrixXd> full_rest_positions,
        Eigen::ConstRef<Eigen::MatrixXi> edges = Eigen::MatrixXi(),
        Eigen::ConstRef<Eigen::MatrixXi> faces = Eigen::MatrixXi(),
        const Eigen::SparseMatrix<double>& displacement_map =
            Eigen::SparseMatrix<double>())
        : CollisionMesh(
              include_vertex,
              orient_vertex,
              std::vector<bool>(full_rest_positions.rows(), false),
              full_rest_positions,
              edges,
              faces,
              displacement_map)
    {
    }

    /// @brief Construct a new Collision Mesh object from a full mesh vertices.
    /// @param include_vertex Vector of bools indicating whether each vertex should be included in the collision mesh.
    /// @param orient_vertex Vector of bools indicating whether each vertex is orientable.
    /// @param obstacle_vertex Vector of bools indicating whether each vertex comes from an obstacle. Like include_vertex, it is indexed by full mesh vertex (|V|).
    /// @param full_rest_positions The vertices of the full mesh at rest (|V| × dim).
    /// @param edges The edges of the collision mesh indexed into the full mesh vertices (|E| × 2).
    /// @param faces The faces of the collision mesh indexed into the full mesh vertices (|F| × 3).
    /// @param displacement_map The displacement mapping from displacements on the full mesh to the collision mesh.
    /// @throws std::invalid_argument if obstacle_vertex does not have one entry per full mesh vertex.
    CollisionMesh(
        const std::vector<bool>& include_vertex,
        const std::vector<bool>& orient_vertex,
        const std::vector<bool>& obstacle_vertex,
        Eigen::ConstRef<Eigen::MatrixXd> full_rest_positions,
        Eigen::ConstRef<Eigen::MatrixXi> edges = Eigen::MatrixXi(),
        Eigen::ConstRef<Eigen::MatrixXi> faces = Eigen::MatrixXi(),
        const Eigen::SparseMatrix<double>& displacement_map =
            Eigen::SparseMatrix<double>());

    /// @brief Helper function that automatically builds include_vertex using construct_is_on_surface.
    /// @param full_rest_positions The full vertices at rest (|FV| × dim).
    /// @param edges The edge matrix of mesh (|E| × 2).
    /// @param faces The face matrix of mesh (|F| × 3).
    /// @return Constructed CollisionMesh.
    static CollisionMesh build_from_full_mesh(
        Eigen::ConstRef<Eigen::MatrixXd> full_rest_positions,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces = Eigen::MatrixXi())
    {
        return CollisionMesh(
            construct_is_on_surface(full_rest_positions.rows(), edges),
            std::vector<bool>(full_rest_positions.rows(), false),
            full_rest_positions, edges, faces);
    }

    // The following functions are used to initialize optional data structures.

    /// @brief Initialize vertex-vertex and edge-vertex adjacencies.
    void init_adjacencies();

    /// @brief Initialize vertex and edge areas.
    void init_area_jacobians();

    /// @brief Get the number of vertices in the collision mesh.
    size_t num_vertices() const { return m_vertex_to_full_vertex.size(); }

    /// @brief Get the number of codimensional vertices in the collision mesh.
    size_t num_codim_vertices() const { return codim_vertices().size(); }

    /// @brief Get the number of codimensional edges in the collision mesh.
    size_t num_codim_edges() const { return codim_edges().size(); }

    /// @brief Get the number of edges in the collision mesh.
    size_t num_edges() const { return edges().rows(); }

    /// @brief Get the number of faces in the collision mesh.
    size_t num_faces() const { return faces().rows(); }

    /// @brief Get the dimension of the mesh.
    size_t dim() const { return m_rest_positions.cols(); }

    /// @brief Get the number of degrees of freedom in the collision mesh.
    size_t ndof() const { return num_vertices() * dim(); }

    /// @brief Get the number of vertices in the full mesh.
    size_t full_num_vertices() const { return m_full_vertex_to_vertex.size(); }

    /// @brief Get the number of degrees of freedom in the full mesh.
    size_t full_ndof() const { return full_num_vertices() * dim(); }

    /// @brief Get the vertices of the collision mesh at rest (|V| × dim).
    const Eigen::MatrixXd& rest_positions() const { return m_rest_positions; }

    /// @brief Get the indices of codimensional vertices of the collision mesh (|CV| × 1).
    const Eigen::VectorXi& codim_vertices() const { return m_codim_vertices; }

    /// @brief Check if vertex i is codimensional.
    bool is_codim_vertex(const index_t i) const { return m_is_codim_vertex[i]; }

    /// @brief Check if vertex i is orientable.
    bool is_orient_vertex(const index_t i) const
    {
        return m_is_orient_vertex[i];
    }

    /// @brief Check if vertex i is from an obstacle.
    bool is_obstacle_vertex(const index_t i) const
    {
        return m_is_obstacle_vertex[i];
    }

    /// @brief Check if edge i is from an obstacle.
    /// @note An edge is an obstacle only if both of its vertices are obstacle
    /// vertices. An edge with one dynamic vertex still moves, so we treat it
    /// as dynamic (e.g., a rope whose end is anchored to a static obstacle).
    bool is_obstacle_edge(const index_t i) const
    {
        return is_obstacle_vertex(edges()(i, 0))
            && is_obstacle_vertex(edges()(i, 1));
    }

    /// @brief Check if face i is from an obstacle.
    /// @note A face is an obstacle only if all three of its vertices are
    /// obstacle vertices. As with edges, a face touching a dynamic vertex
    /// moves, so we treat it as dynamic.
    bool is_obstacle_face(const index_t i) const
    {
        return is_obstacle_vertex(faces()(i, 0))
            && is_obstacle_vertex(faces()(i, 1))
            && is_obstacle_vertex(faces()(i, 2));
    }

    /// @brief Get the indices of codimensional edges of the collision mesh (|CE| × 1).
    const Eigen::VectorXi& codim_edges() const { return m_codim_edges; }

    /// @brief Check if edge i is codimensional.
    bool is_codim_edge(const index_t i) const { return m_is_codim_edge[i]; }

    /// @brief Get the edges of the collision mesh (|E| × 2).
    const Eigen::MatrixXi& edges() const { return m_edges; }

    /// @brief Get the faces of the collision mesh (|F| × 3).
    const Eigen::MatrixXi& faces() const { return m_faces; }

    /// @brief Get the mapping from faces to edges of the collision mesh (|F| × 3).
    const Eigen::MatrixXi& faces_to_edges() const { return m_faces_to_edges; }

    /// @brief Compute the rest length of an edge.
    double edge_length(const index_t edge_id) const;

    /// @brief Compute the maximum rest length of all edges.
    double max_edge_length() const;

    /// @brief Compute the unit normal of each face for the given vertex positions.
    /// @note 3D only (requires triangular faces).
    /// @param vertices The vertex positions of the collision mesh (|V| × 3).
    /// @return The per-face unit normals (size |F|).
    std::vector<Eigen::Vector3d>
    face_normals(Eigen::ConstRef<Eigen::MatrixXd> vertices) const;

    /// @brief Get the mapping from vertices to edges of the collision mesh.
    const std::vector<std::vector<index_t>>& vertices_to_edges() const
    {
        return m_vertices_to_edges;
    }

    /// @brief Get the mapping from vertices to faces of the collision mesh.
    const std::vector<std::vector<index_t>>& vertices_to_faces() const
    {
        return m_vertices_to_faces;
    }

    /// @brief Get the mapping from edges to faces of the collision mesh.
    /// @return A vector of size |E|, where each entry is a vector of face
    /// indices adjacent to that edge.
    const std::vector<std::vector<index_t>>& edges_to_faces() const
    {
        return m_edges_to_faces;
    }

    // -----------------------------------------------------------------------

    /// @brief Compute the vertex positions from the positions of the full mesh.
    /// @param full_positions The vertex positions of the full mesh (|FV| × dim).
    /// @return The vertex positions of the collision mesh (|V| × dim).
    virtual Eigen::MatrixXd
    vertices(Eigen::ConstRef<Eigen::MatrixXd> full_positions) const;

    /// @brief Compute the vertex positions from vertex displacements on the full mesh.
    /// @param full_displacements The vertex displacements on the full mesh (|FV| × dim).
    /// @return The vertex positions of the collision mesh (|V| × dim).
    Eigen::MatrixXd displace_vertices(
        Eigen::ConstRef<Eigen::MatrixXd> full_displacements) const;

    /// @brief Map vertex displacements on the full mesh to vertex displacements on the collision mesh.
    /// @param full_displacements The vertex displacements on the full mesh (|FV| × dim).
    /// @return The vertex displacements on the collision mesh (|V| × dim).
    Eigen::MatrixXd map_displacements(
        Eigen::ConstRef<Eigen::MatrixXd> full_displacements) const;

    /// @brief Map a vertex ID to the corresponding vertex ID in the full mesh.
    /// @param id Vertex ID in the collision mesh.
    /// @return Vertex ID in the full mesh.
    index_t to_full_vertex_id(const index_t id) const
    {
        assert(id < m_vertex_to_full_vertex.size());
        return m_vertex_to_full_vertex[id];
    }

    /// @brief Get the complete mapping of vertex IDs to their corresponding vertex IDs in the full mesh.
    /// @return Vector of size num_vertices() where each entry is the full vertex ID corresponding to the collision mesh vertex ID.
    const Eigen::VectorXi& to_full_vertex_id() const
    {
        return m_vertex_to_full_vertex;
    }

    /// @brief Map a vector quantity on the collision mesh to the full mesh.
    /// This is useful for mapping gradients from the collision mesh to the full
    /// mesh (i.e., applies the chain-rule).
    /// @param x Vector quantity on the collision mesh with size equal to ndof().
    /// @return Vector quantity on the full mesh with size equal to full_ndof().
    Eigen::VectorXd to_full_dof(Eigen::ConstRef<Eigen::VectorXd> x) const;

    /// @brief Map a matrix quantity on the collision mesh to the full mesh.
    /// This is useful for mapping Hessians from the collision mesh to the full
    /// mesh (i.e., applies the chain-rule).
    /// @param X Matrix quantity on the collision mesh with size equal to ndof() × ndof().
    /// @return Matrix quantity on the full mesh with size equal to full_ndof() × full_ndof().
    Eigen::SparseMatrix<double>
    to_full_dof(const Eigen::SparseMatrix<double>& X) const;

    /// @brief Whether the full ↔ collision DOF map is a pure selection matrix.
    /// This is the case unless a (non-empty) displacement map was provided at
    /// construction. When true, to_full_dof() is equivalent to scattering each
    /// collision DOF to the full DOF of the same vertex and component, so
    /// derivatives can be assembled directly in full-mesh DOFs instead of
    /// applying to_full_dof() after the fact. The scalar index of that scatter
    /// depends on IPC_TOOLKIT_VERTEX_DERIVATIVE_LAYOUT: collision DOF `i` maps
    /// to full DOF `dim * to_full_vertex_id(i / dim) + i % dim` when the layout
    /// is RowMajor (the default), and to `full_num_vertices() * d +
    /// to_full_vertex_id(v)` for collision DOF `num_vertices() * d + v` when it
    /// is ColMajor.
    bool is_selection_dof_map() const { return m_is_selection_dof_map; }

    // -----------------------------------------------------------------------

    /// @brief Get the vertex-vertex adjacency matrix.
    const std::vector<std::vector<index_t>>& vertex_vertex_adjacencies() const
    {
        if (!are_adjacencies_initialized()) {
            log_and_throw_error(
                "Vertex-vertex adjacencies not initialized. Call init_adjacencies() first.");
        }
        return m_vertex_vertex_adjacencies;
    }

    /// @brief Get the vertex-edge adjacency matrix.
    const std::vector<std::vector<index_t>>& vertex_edge_adjacencies() const
    {
        if (!are_adjacencies_initialized()) {
            log_and_throw_error(
                "Vertex-edge adjacencies not initialized. Call init_adjacencies() first.");
        }
        return m_vertex_edge_adjacencies;
    }

    /// @brief Get the vertex-face adjacency matrix.
    const std::vector<std::vector<index_t>>& vertex_face_adjacencies() const
    {
        if (!are_adjacencies_initialized()) {
            log_and_throw_error(
                "Vertex-face adjacencies not initialized. Call init_adjacencies() first.");
        }
        return m_vertex_face_adjacencies;
    }

    /// @brief Get the edge-vertex adjacency matrix.
    const std::vector<std::vector<index_t>>& edge_vertex_adjacencies() const
    {
        if (!are_adjacencies_initialized()) {
            log_and_throw_error(
                "Edge-vertex adjacencies not initialized. Call init_adjacencies() first.");
        }
        return m_edge_vertex_adjacencies;
    }

    /// @brief Determine if the adjacencies have been initialized by calling init_adjacencies().
    bool are_adjacencies_initialized() const
    {
        return !m_vertex_vertex_adjacencies.empty()
            && !m_vertex_edge_adjacencies.empty()
            && !m_edge_vertex_adjacencies.empty();
    }

    /// @brief Is a vertex on the boundary of the collision mesh?
    /// @param vi Vertex ID.
    /// @return True if the vertex is on the boundary of the collision mesh.
    bool is_vertex_on_boundary(const index_t vi) const
    {
        return m_is_vertex_on_boundary[vi];
    }

    /// @brief Get the barycentric area of a vertex.
    /// @param vi Vertex ID.
    /// @return Barycentric area of vertex vi.
    double vertex_area(const size_t vi) const { return m_vertex_areas[vi]; }

    /// @brief Get the barycentric area of the vertices.
    const Eigen::VectorXd& vertex_areas() const { return m_vertex_areas; }

    /// @brief Get the area of the faces (3D).
    const Eigen::VectorXd& face_areas() const { return m_face_areas; }

    /// @brief Override the vertex areas used as collision weights.
    /// @note Use this when the quadrature weight of a vertex is not its barycentric area (e.g., axisymmetric models where each vertex stands for a ring of contact). Collisions built before this call keep their old weights.
    /// @note Custom areas do not support shape derivatives: this throws if the area Jacobians were already initialized, and init_area_jacobians() throws afterwards.
    /// @param vertex_areas New vertex areas (size num_vertices()). Must be finite and non-negative (zero is allowed, e.g., for axisymmetric primitives on the symmetry axis).
    void set_vertex_areas(Eigen::ConstRef<Eigen::VectorXd> vertex_areas);

    /// @brief Get the gradient of the barycentric area of a vertex wrt the rest positions of all points.
    /// @param vi Vertex ID.
    /// @return Gradient of the barycentric area of vertex vi wrt the rest positions of all points.
    const Eigen::SparseVector<double>&
    vertex_area_gradient(const size_t vi) const
    {
        if (!are_area_jacobians_initialized()) {
            log_and_throw_error(
                "Vertex area Jacobian not initialized. Call init_area_jacobians() first.");
        }
        return m_vertex_area_jacobian[vi];
    }

    /// @brief Get the barycentric area of an edge.
    /// @param ei Edge ID.
    /// @return Barycentric area of edge ei.
    double edge_area(const size_t ei) const { return m_edge_areas[ei]; }

    /// @brief Get the barycentric area of the edges.
    const Eigen::VectorXd& edge_areas() const { return m_edge_areas; }

    /// @brief Override the edge areas used as collision weights.
    /// @note See set_vertex_areas() for the caveats on stale collisions and shape derivatives.
    /// @param edge_areas New edge areas (size num_edges()). Must be finite and non-negative (zero is allowed, e.g., for axisymmetric primitives on the symmetry axis).
    void set_edge_areas(Eigen::ConstRef<Eigen::VectorXd> edge_areas);

    /// @brief Get the gradient of the barycentric area of an edge wrt the rest positions of all points.
    /// @param ei Edge ID.
    /// @return Gradient of the barycentric area of edge ei wrt the rest positions of all points.
    const Eigen::SparseVector<double>& edge_area_gradient(const size_t ei) const
    {
        if (!are_area_jacobians_initialized()) {
            log_and_throw_error(
                "Edge area Jacobian not initialized. Call init_area_jacobians() first.");
        }
        return m_edge_area_jacobian[ei];
    }

    /// @brief Determine if the area Jacobians have been initialized by calling init_area_jacobians().
    bool are_area_jacobians_initialized() const
    {
        return m_vertex_area_jacobian.size() == num_vertices()
            && m_edge_area_jacobian.size() == num_edges();
    }

    // -----------------------------------------------------------------------
    // Thickness

    /// @brief Determine if the primitives have a thickness (see set_thickness()).
    bool has_thickness() const { return m_vertex_thickness.size() > 0; }

    /// @brief Get the thickness of a vertex (zero without a thickness).
    /// @param vi Vertex ID.
    /// @return Thickness of vertex vi.
    double vertex_thickness(const index_t vi) const
    {
        return has_thickness() ? m_vertex_thickness[vi] : 0.0;
    }

    /// @brief Get the thickness of an edge (zero without a thickness).
    /// @param ei Edge ID.
    /// @return Thickness of edge ei.
    double edge_thickness(const index_t ei) const
    {
        return has_thickness() ? m_edge_thickness[ei] : 0.0;
    }

    /// @brief Get the thickness of a face (zero without a thickness).
    /// @param fi Face ID.
    /// @return Thickness of face fi.
    double face_thickness(const index_t fi) const
    {
        return has_thickness() ? m_face_thickness[fi] : 0.0;
    }

    /// @brief Get the thickness of the vertices (empty without a thickness).
    const Eigen::VectorXd& vertex_thicknesses() const
    {
        return m_vertex_thickness;
    }

    /// @brief Get the thickness of the edges (empty without a thickness).
    const Eigen::VectorXd& edge_thicknesses() const { return m_edge_thickness; }

    /// @brief Get the thickness of the faces (empty without a thickness).
    const Eigen::VectorXd& face_thicknesses() const { return m_face_thickness; }

    /// @brief Get the largest thickness of any primitive (zero without a thickness).
    double max_thickness() const { return m_max_thickness; }

    /// @brief Get the sum of a pair's two primitives' thicknesses (zero without a thickness).
    /// @tparam Candidate A candidate or collision type with a thickness(vertex_thickness, edge_thickness, face_thickness) method.
    /// @param candidate The pair of primitives, whose IDs index this mesh.
    /// @return How much farther apart than the minimum distance the pair rests.
    template <typename Candidate>
    double pair_thickness(const Candidate& candidate) const
    {
        return has_thickness()
            ? candidate.thickness(
                  m_vertex_thickness, m_edge_thickness, m_face_thickness)
            : 0.0;
    }

    /// @brief Give every vertex, edge, and face a thickness.
    ///
    /// Each primitive is offset outward by its thickness, so two primitives
    /// touch when they are the sum of their thicknesses apart. Collisions
    /// built from this mesh add that sum to their minimum distance
    /// (NormalCollision::dmin), the broad phase inflates each primitive's box
    /// by its thickness, and CCD stops each pair at that sum plus the minimum
    /// distance. A sheet of total thickness h, for example, gives each of its
    /// primitives h / 2.
    ///
    /// @note Collisions and candidates built before this call keep their old distances.
    /// @note CCD stops each edge-edge and face-vertex pair at its own thickness, while the collision it reduces to (e.g., vertex-vertex at a face's corner) keeps that sub-primitive's thickness. Keep each vertex and edge no thicker than the thickest face or edge containing it, as set_vertex_thickness() and set_face_thickness() do, or a collision-free step can end inside such a collision's minimum distance.
    /// @param vertex_thickness Thickness of each vertex (size num_vertices()). Must be finite and non-negative, as must the others.
    /// @param edge_thickness Thickness of each edge (size num_edges()).
    /// @param face_thickness Thickness of each face (size num_faces()).
    void set_thickness(
        Eigen::ConstRef<Eigen::VectorXd> vertex_thickness,
        Eigen::ConstRef<Eigen::VectorXd> edge_thickness,
        Eigen::ConstRef<Eigen::VectorXd> face_thickness);

    /// @brief Give each vertex a thickness, which its edges and faces inherit.
    ///
    /// An edge or face takes the largest thickness of its vertices. This suits
    /// thickness given per vertex, such as rods of varying radius.
    ///
    /// @see set_thickness()
    /// @param vertex_thickness Thickness of each vertex (size num_vertices()).
    void
    set_vertex_thickness(Eigen::ConstRef<Eigen::VectorXd> vertex_thickness);

    /// @brief Give each face a thickness, which its edges and vertices inherit.
    ///
    /// An edge or vertex takes the largest thickness of the faces it bounds, so
    /// a seam between a thick and a thin panel is as thick as the thick one. An
    /// edge on no face takes the larger thickness of its two vertices. This
    /// suits thickness that is piecewise constant over the surface, such as
    /// garment panels of different fabrics.
    ///
    /// @see set_thickness()
    /// @param face_thickness Thickness of each face (size num_faces()).
    /// @param vertex_thickness Least thickness of each vertex (size num_vertices()), or empty for zero. It is the whole thickness of a vertex on no face.
    void set_face_thickness(
        Eigen::ConstRef<Eigen::VectorXd> face_thickness,
        Eigen::ConstRef<Eigen::VectorXd> vertex_thickness = Eigen::VectorXd());

    /// @brief Remove the primitives' thickness.
    void clear_thickness();

    // -----------------------------------------------------------------------

    /// @brief Construct a vector of bools indicating whether each vertex is on the surface.
    /// @param num_vertices The number of vertices in the mesh.
    /// @param edges The surface edges of the mesh (|E| × 2).
    /// @param codim_vertices The indices of codimensional vertices (|CV| × 1).
    /// @return A vector of bools indicating whether each vertex is on the surface.
    static std::vector<bool> construct_is_on_surface(
        const size_t num_vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::VectorXi> codim_vertices = Eigen::VectorXi());

    /// @brief Construct a matrix that maps from the faces' edges to rows in the edges matrix.
    /// @param faces The face matrix of mesh (|F| × 3).
    /// @param edges The edge matrix of mesh (|E| × 2).
    /// @return Matrix that maps from the faces' edges to rows in the edges matrix.
    static Eigen::MatrixXi construct_faces_to_edges(
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        Eigen::ConstRef<Eigen::MatrixXi> edges);

    /// @brief Convert a matrix meant for M_V * vertices to M_dof * x by duplicating the entries dim times.
    static Eigen::SparseMatrix<double> vertex_matrix_to_dof_matrix(
        const Eigen::SparseMatrix<double>& M_V, int dim);

    /// A filter for determining if two vertices (and the primitives containing
    /// them) can collide. By default all primitives can collide with all other
    /// primitives.
    CollisionFilter can_collide;

    /// @brief Analytic planes in the scene that can be collided with.
    /// This is useful for representing infinite planes (e.g., the ground plane)
    /// or planes that are not part of the collision mesh. A plane is a static
    /// obstacle, so it never collides with an obstacle vertex (see
    /// is_obstacle_vertex()).
    std::vector<Eigen::Hyperplane<double, 3>> planes;

protected:
    // -----------------------------------------------------------------------
    // Helper initialization functions

    /// @brief Initialize map from edges to adjacent faces.
    void init_edges_to_faces();

    /// @brief Initialize the codimensional vertices.
    void init_codim_vertices();

    /// @brief Initialize the codimensional edges.
    void init_codim_edges();

    /// @brief Initialize the selection matrix from full vertices/DOF to collision vertices/DOF.
    void init_selection_matrices(const int dim);

    /// @brief Initialize vertex and edge areas.
    void init_areas();

    // -----------------------------------------------------------------------

    /// @brief The full vertex positions at rest (|FV| × dim).
    Eigen::MatrixXd m_full_rest_positions;
    /// @brief The vertex positions at rest (|V| × dim).
    Eigen::MatrixXd m_rest_positions;
    /// @brief The mask of codimensional vertices (|V|).
    std::vector<bool> m_is_codim_vertex;
    /// @brief The mask of orientable vertices (|V|).
    std::vector<bool> m_is_orient_vertex;
    /// @brief The mask of obstacle vertices (|V|).
    std::vector<bool> m_is_obstacle_vertex;
    /// @brief The indices of codimensional vertices (|CV| × 1).
    Eigen::VectorXi m_codim_vertices;
    /// @brief The mask of codimensional edges (|E|).
    std::vector<bool> m_is_codim_edge;
    /// @brief The indices of codimensional edges (|CE| × 1).
    Eigen::VectorXi m_codim_edges;
    /// @brief Edges as rows of indicies into vertices (|E| × 2).
    Eigen::MatrixXi m_edges;
    /// @brief Triangular faces as rows of indicies into vertices (|F| × 3).
    Eigen::MatrixXi m_faces;
    /// @brief Map from faces edges to rows of edges (|F| × 3).
    Eigen::MatrixXi m_faces_to_edges;
    /// @brief Map from edges to adjacent faces (|E| entries, variable length).
    std::vector<std::vector<index_t>> m_edges_to_faces;

    /// @brief Map from full vertices to collision vertices.
    /// @note Negative values indicate full vertex is dropped.
    Eigen::VectorXi m_full_vertex_to_vertex;
    /// @brief Map from collision vertices to full vertices.
    Eigen::VectorXi m_vertex_to_full_vertex;

    /// @brief Selection matrix S ∈ ℝ^{collision×full} for vertices
    Eigen::SparseMatrix<double> m_select_vertices;
    /// @brief Selection matrix S ∈ ℝ^{(dim*collision)×(dim*full)} for DOF
    Eigen::SparseMatrix<double> m_select_dof;

    /// @brief Mapping from full displacements to collision displacements
    /// @note this is premultiplied by m_select_vertices
    Eigen::SparseMatrix<double> m_displacement_map;
    /// @brief Mapping from full displacements DOF to collision displacements DOF
    /// @note this is premultiplied by m_select_dof
    Eigen::SparseMatrix<double> m_displacement_dof_map;
    /// @brief Whether the user-provided displacement map is the identity
    /// (i.e., m_displacement_dof_map is a pure selection matrix).
    bool m_is_selection_dof_map = true;

    /// @brief Vertices adjacent to vertices
    std::vector<std::vector<index_t>> m_vertex_vertex_adjacencies;
    /// @brief Edges adjacent to vertices
    std::vector<std::vector<index_t>> m_vertex_edge_adjacencies;
    /// @brief Faces adjacent to vertices
    std::vector<std::vector<index_t>> m_vertex_face_adjacencies;
    /// @brief Vertices adjacent to edges (i.e., vertices are on a triangle that contains the edge but not the edge itself)
    std::vector<std::vector<index_t>> m_edge_vertex_adjacencies;

    /// @brief For each vertex, the faces adjacent to it.
    std::vector<std::vector<index_t>> m_vertices_to_faces;
    /// @brief For each vertex, the edges adjacent to it.
    std::vector<std::vector<index_t>> m_vertices_to_edges;

    /// @brief Is vertex on the boundary of the triangle mesh in 3D or polyline in 2D?
    std::vector<bool> m_is_vertex_on_boundary;

    /// @brief Vertex areas
    /// 2D: 1/2 sum of length of connected edges
    /// 3D: 1/3 sum of area of connected triangles
    Eigen::VectorXd m_vertex_areas;
    /// @brief Edge areas
    /// 3D: 1/3 sum of area of connected triangles
    Eigen::VectorXd m_edge_areas;
    /// @brief Were the areas overridden by the user (so the Jacobians no longer match)?
    bool m_has_custom_areas = false;

    /// @brief Face areas
    /// 3D: per-face area
    Eigen::VectorXd m_face_areas;

    // Stored as a std::vector so it is easier to access the rows directly.
    /// @brief The rows of the Jacobian of the vertex areas vector.
    std::vector<Eigen::SparseVector<double>> m_vertex_area_jacobian;
    /// @brief The rows of the Jacobian of the edge areas vector.
    std::vector<Eigen::SparseVector<double>> m_edge_area_jacobian;

    /// @brief Thickness of each vertex (empty without a thickness).
    Eigen::VectorXd m_vertex_thickness;
    /// @brief Thickness of each edge (empty without a thickness).
    Eigen::VectorXd m_edge_thickness;
    /// @brief Thickness of each face (empty without a thickness).
    Eigen::VectorXd m_face_thickness;
    /// @brief Largest thickness of any primitive.
    double m_max_thickness = 0;
};

} // namespace ipc
