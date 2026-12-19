#include <ipc/candidates/candidate_vector.hpp>
#include <common.hpp>

#include <ipc/candidates/candidates.hpp>

using namespace ipc;

void define_candidates(py::module_& m)
{
    py::class_<Candidates>(m, "Candidates")
        .def(py::init())
        .def(
            "build",
            py::overload_cast<
                const CollisionMesh&, Eigen::ConstRef<Eigen::MatrixXd>,
                const double, BroadPhase*, const bool,
                const std::optional<BroadPhase::DistanceFilter>&>(
                &Candidates::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of discrete collision detection candidates.

            Parameters:
                mesh: The surface of the collision mesh.
                vertices: Surface vertex positions (rowwise).
                inflation_radius: Amount to inflate the bounding boxes. With a distance filter it is raised to at least half the filter's threshold.
                broad_phase: Broad phase to use.
                all_types: Also detect the candidate types only ESP needs.
                distance_filter: Optional exact-distance candidate culling (see BroadPhase.DistanceFilter). Raises if the broad phase cannot apply it. Ignored, with a warning, for meshes with per-primitive thicknesses.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "inflation_radius"_a = 0,
            "broad_phase"_a = nullptr, "all_types"_a = false,
            "distance_filter"_a = py::none())
        .def(
            "build",
            py::overload_cast<
                const CollisionMesh&, Eigen::ConstRef<Eigen::MatrixXd>,
                Eigen::ConstRef<Eigen::MatrixXd>, const double, BroadPhase*>(
                &Candidates::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of continuous collision detection candidates.

            Note:
                Assumes the trajectory is linear.

            Parameters:
                mesh: The surface of the collision mesh.
                vertices_t0: Surface vertex starting positions (rowwise).
                vertices_t1: Surface vertex ending positions (rowwise).
                inflation_radius: Amount to inflate the bounding boxes.
                broad_phase: Broad phase to use.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices_t0"_a, "vertices_t1"_a,
            "inflation_radius"_a = 0, "broad_phase"_a = nullptr)
        .def("__len__", &Candidates::size)
        .def("empty", &Candidates::empty)
        .def("clear", &Candidates::clear)
        .def(
            "__getitem__",
            // Python is dynamically typed, so the concrete candidate type is
            // returned rather than a common base. The reference points into the
            // vector that holds it, with the Candidates object kept alive for
            // as long as the reference lives.
            [](py::object self, size_t i) {
                return self.cast<Candidates&>().visit(i, [&](auto& candidate) {
                    return py::cast(
                        &candidate, py::return_value_policy::reference_internal,
                        self);
                });
            },
            "i"_a)
        .def(
            "is_step_collision_free", &Candidates::is_step_collision_free,
            R"ipc_Qu8mg5v7(
            Determine if the step is collision free from the set of candidates.

            Note:
                Assumes the trajectory is linear.

            Parameters:
                mesh: The collision mesh.
                vertices_t0: Surface vertex starting positions (rowwise).
                vertices_t1: Surface vertex ending positions (rowwise).
                min_distance: Deprecated: give the mesh a thickness (CollisionMesh.set_thickness) instead. If given, every pair keeps this distance and the mesh's thickness is ignored; otherwise each pair keeps its two primitives' thicknesses (zero without a thickness).
                narrow_phase_ccd: The narrow phase CCD algorithm to use.

            Returns:
                True if <b>any</b> collisions occur.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices_t0"_a, "vertices_t1"_a,
            "min_distance"_a = py::none(),
            "narrow_phase_ccd"_a = DEFAULT_NARROW_PHASE_CCD)
        .def(
            "compute_collision_free_stepsize",
            &Candidates::compute_collision_free_stepsize,
            R"ipc_Qu8mg5v7(
            Computes a maximal step size that is collision free using the set of collision candidates.

            Note:
                Assumes the trajectory is linear.

            Parameters:
                mesh: The collision mesh.
                vertices_t0: Surface vertex starting positions (rowwise). Assumed to be intersection free.
                vertices_t1: Surface vertex ending positions (rowwise).
                min_distance: Deprecated: give the mesh a thickness (CollisionMesh.set_thickness) instead. If given, every pair keeps this distance and the mesh's thickness is ignored; otherwise each pair keeps its two primitives' thicknesses (zero without a thickness).
                narrow_phase_ccd: The narrow phase CCD algorithm to use.
                initial_earliest_toi: An earliest time of impact already known, e.g. from candidates checked elsewhere. The result is at most this, and queries that cannot beat it stop early.

            Returns:
                A step-size :math:`\in [0, 1]` that is collision free. A value of 1.0 if a full step and 0.0 is no step.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices_t0"_a, "vertices_t1"_a,
            "min_distance"_a = py::none(),
            "narrow_phase_ccd"_a = DEFAULT_NARROW_PHASE_CCD,
            "initial_earliest_toi"_a = 1.0)
        .def(
            "compute_noncandidate_conservative_stepsize",
            &Candidates::compute_noncandidate_conservative_stepsize,
            R"ipc_Qu8mg5v7(
            Computes a conservative bound on the largest-feasible step size for surface primitives not in collision.

            Parameters:
                mesh: The collision mesh.
                displacements: Surface vertex displacements (rowwise).
                dhat: Barrier activation distance.

            Returns:
                A step-size :math:`\in [0, 1]` that is collision free for non-candidate elements.
            )ipc_Qu8mg5v7",
            "mesh"_a, "displacements"_a, "dhat"_a)
        .def(
            "compute_cfl_stepsize", &Candidates::compute_cfl_stepsize,
            R"ipc_Qu8mg5v7(
            Computes a CFL-inspired CCD maximum step step size.

            Parameters:
                mesh: The collision mesh.
                vertices_t0: Surface vertex starting positions (rowwise).
                vertices_t1: Surface vertex ending positions (rowwise).
                dhat: Barrier activation distance.
                min_distance: Deprecated: give the mesh a thickness (CollisionMesh.set_thickness) instead. If given, every pair keeps this distance and the mesh's thickness is ignored; otherwise each pair keeps its two primitives' thicknesses (zero without a thickness).
                broad_phase: Broad phase algorithm to use.
                narrow_phase_ccd: Narrow phase CCD algorithm to use.

            Returns:
                A step-size :math:`\in [0, 1]` that is collision free.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices_t0"_a, "vertices_t1"_a, "dhat"_a,
            "min_distance"_a = py::none(), "broad_phase"_a = nullptr,
            "narrow_phase_ccd"_a = DEFAULT_NARROW_PHASE_CCD)
        .def(
            "compute_per_vertex_safe_distances",
            &Candidates::compute_per_vertex_safe_distances,
            R"ipc_Qu8mg5v7(
            Compute the maximum distance each vertex can move independently without colliding with any other element.

            Notes:
                - Caps the value at the inflation radius used to build the candidates.

            Parameters:
                mesh: The collision mesh.
                vertices: Collision mesh vertex positions (rowwise).
                inflation_radius: The inflation radius used to build the candidates.
                min_distance: Deprecated: give the mesh a thickness (CollisionMesh.set_thickness) instead. If given, every pair keeps this distance and the mesh's thickness is ignored; otherwise each pair keeps its two primitives' thicknesses (zero without a thickness).

            Returns:
                A vector of minimum distances, one for each vertex.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "inflation_radius"_a,
            "min_distance"_a = py::none())
        .def(
            "edge_vertex_to_vertex_vertex",
            [](const Candidates& C, const CollisionMesh& mesh,
               Eigen::ConstRef<Eigen::MatrixXd> vertices, py::object is_active)
                -> ipc::CandidateVector<VertexVertexCandidate> {
                std::function<bool(double)> is_active_fn = [](double) {
                    return true;
                };
                if (!is_active.is_none()) {
                    is_active_fn =
                        is_active.cast<std::function<bool(double)>>();
                }
                return C.edge_vertex_to_vertex_vertex(
                    mesh, vertices, is_active_fn);
            },
            R"ipc_Qu8mg5v7(
            Converts edge-vertex candidates to vertex-vertex candidates.

            Parameters:
                mesh: The collision mesh.
                vertices: Collision mesh vertex positions (rowwise).
                is_active: A function to determine if a candidate is active.
                           If None, uses the default (always true).

            Returns:
                A list of vertex-vertex candidates.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "is_active"_a = py::none())
        .def(
            "face_vertex_to_vertex_vertex",
            [](const Candidates& C, const CollisionMesh& mesh,
               Eigen::ConstRef<Eigen::MatrixXd> vertices, py::object is_active)
                -> ipc::CandidateVector<VertexVertexCandidate> {
                std::function<bool(double)> is_active_fn = [](double) {
                    return true;
                };
                if (!is_active.is_none()) {
                    is_active_fn =
                        is_active.cast<std::function<bool(double)>>();
                }
                return C.face_vertex_to_vertex_vertex(
                    mesh, vertices, is_active_fn);
            },
            R"ipc_Qu8mg5v7(
            Converts face-vertex candidates to vertex-vertex candidates.

            Parameters:
                mesh: The collision mesh.
                vertices: Collision mesh vertex positions (rowwise).
                is_active: A function to determine if a candidate is active.
                           If None, uses the default (always true).

            Returns:
                A list of vertex-vertex candidates.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "is_active"_a = py::none())
        .def(
            "face_vertex_to_edge_vertex",
            [](const Candidates& C, const CollisionMesh& mesh,
               Eigen::ConstRef<Eigen::MatrixXd> vertices, py::object is_active)
                -> ipc::CandidateVector<EdgeVertexCandidate> {
                std::function<bool(double)> is_active_fn = [](double) {
                    return true;
                };
                if (!is_active.is_none()) {
                    is_active_fn =
                        is_active.cast<std::function<bool(double)>>();
                }
                return C.face_vertex_to_edge_vertex(
                    mesh, vertices, is_active_fn);
            },
            R"ipc_Qu8mg5v7(
            Converts face-vertex candidates to edge-vertex candidates.

            Parameters:
                mesh: The collision mesh.
                vertices: Collision mesh vertex positions (rowwise).
                is_active: A function to determine if a candidate is active.
                           If None, uses the default (always true).

            Returns:
                A list of edge-vertex candidates.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "is_active"_a = py::none())
        .def(
            "edge_edge_to_edge_vertex",
            [](const Candidates& C, const CollisionMesh& mesh,
               Eigen::ConstRef<Eigen::MatrixXd> vertices, py::object is_active)
                -> ipc::CandidateVector<EdgeVertexCandidate> {
                std::function<bool(double)> is_active_fn = [](double) {
                    return true;
                };
                if (!is_active.is_none()) {
                    is_active_fn =
                        is_active.cast<std::function<bool(double)>>();
                }
                return C.edge_edge_to_edge_vertex(mesh, vertices, is_active_fn);
            },
            R"ipc_Qu8mg5v7(
            Converts edge-edge candidates to edge-vertex candidates.

            Parameters:
                mesh: The collision mesh.
                vertices: Collision mesh vertex positions (rowwise).
                is_active: A function to determine if a candidate is active.
                           If None, uses the default (always true).

            Returns:
                A list of edge-vertex candidates.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "is_active"_a = py::none())
        .def(
            "write_obj", &Candidates::write_obj, "filename"_a, "vertices"_a,
            "edges"_a, "faces"_a)
        .def(
            "save_obj",
            [](const Candidates& self, const std::string& filename,
               Eigen::ConstRef<Eigen::MatrixXd> vertices,
               Eigen::ConstRef<Eigen::MatrixXi> edges,
               Eigen::ConstRef<Eigen::MatrixXi> faces) {
                if (PyErr_WarnEx(
                        PyExc_DeprecationWarning,
                        "Candidates.save_obj is deprecated. Use "
                        "Candidates.write_obj instead.",
                        1)
                    == -1) {
                    throw py::error_already_set();
                }
                return self.write_obj(filename, vertices, edges, faces);
            },
            "Deprecated: use write_obj instead.", "filename"_a, "vertices"_a,
            "edges"_a, "faces"_a)
        .def_readwrite("vv_candidates", &Candidates::vv_candidates)
        .def_readwrite("ev_candidates", &Candidates::ev_candidates)
        .def_readwrite("ee_candidates", &Candidates::ee_candidates)
        .def_readwrite("fv_candidates", &Candidates::fv_candidates)
        .def_readwrite("pv_candidates", &Candidates::pv_candidates)
        .def_readwrite(
            "has_all_types", &Candidates::has_all_types,
            "Whether these candidates include the types only ESP needs (set by build(all_types=...)).");
}
