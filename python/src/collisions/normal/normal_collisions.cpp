#include <common.hpp>

#include <ipc/collisions/normal/normal_collisions.hpp>
#include <ipc/gcp/gcp_collisions.hpp>
#include <ipc/esp/esp_collisions.hpp>

using namespace ipc;

template <typename collision_type, typename parent_type>
void define_smooth_collision_template(py::module_& m, const std::string& name)
{
    py::class_<collision_type, parent_type>(m, name.c_str())
        .def("name", &collision_type::name, "Get the type name of collision")
        .def(
            "num_vertices", &collision_type::num_vertices,
            "Get the number of vertices");
}

void define_smooth_collisions(py::module_& m, const std::string& name)
{
    py::class_<GCPCollisions>(m, name.c_str())
        .def(py::init())
        .def(
            "compute_adaptive_dhat", &GCPCollisions::compute_adaptive_dhat,
            R"ipc_Qu8mg5v7(
            Compute the per-element adaptive dhat from the rest configuration.

            Note:
                Must be called before build() when using use_adaptive_dhat=True.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.
                params: GCPParameters.
                broad_phase: Broad phase method.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "params"_a, "broad_phase"_a = nullptr)
        .def(
            "build",
            py::overload_cast<
                const CollisionMesh&, Eigen::ConstRef<Eigen::MatrixXd>,
                const GCPParameters, const bool, BroadPhase*>(
                &GCPCollisions::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of collisions used to compute the barrier potential.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.
                param: GCPParameters.
                use_adaptive_dhat: If the adaptive dhat should be used.
                broad_phase: Broad phase method.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "param"_a, "use_adaptive_dhat"_a = false,
            "broad_phase"_a = nullptr)
        .def(
            "compute_minimum_distance",
            &GCPCollisions::compute_minimum_distance,
            R"ipc_Qu8mg5v7(
            Computes the minimum distance between any non-adjacent elements.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.

            Returns:
                The minimum distance between any non-adjacent elements.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a)
        .def("__len__", &GCPCollisions::size, "Get the number of collisions.")
        .def(
            "empty", &GCPCollisions::empty,
            "Get if the collision set is empty.")
        .def("clear", &GCPCollisions::clear, "Clear the collision set.")
        .def(
            "__getitem__",
            [](GCPCollisions& self, size_t i) ->
            typename GCPCollisions::value_type& { return self[i]; },
            py::return_value_policy::reference,
            R"ipc_Qu8mg5v7(
            Get a reference to collision at index i.

            Parameters:
                i: The index of the collision.

            Returns:
                A reference to the collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def(
            "to_string", &GCPCollisions::to_string, "mesh"_a, "vertices"_a,
            "param"_a)
        .def(
            "n_candidates", &GCPCollisions::n_candidates,
            "Get the number of candidates.");
}

void define_esp_collisions(py::module_& m)
{
    py::class_<ESPCollisions>(m, "ESPCollisions")
        .def(py::init())
        .def(
            "build",
            py::overload_cast<
                const CollisionMesh&, Eigen::ConstRef<Eigen::MatrixXd>,
                const ESPParameters&, BroadPhase*>(&ESPCollisions::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of collisions used to compute the potential.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.
                param: ESPParameters.
                broad_phase: Broad phase method.
            )ipc_Qu8mg5v7",
            py::arg("mesh"), py::arg("vertices"), py::arg("param"),
            py::arg("broad_phase") = nullptr)
        .def(
            "compute_minimum_distance",
            &ESPCollisions::compute_minimum_distance,
            R"ipc_Qu8mg5v7(
            Computes the minimum squared distance over the collision candidates
            found by build().

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.

            Returns:
                The minimum squared distance, or inf if there are no candidates.
            )ipc_Qu8mg5v7",
            py::arg("mesh"), py::arg("vertices"))
        .def("__len__", &ESPCollisions::size, "Get the number of collisions.")
        .def(
            "empty", &ESPCollisions::empty,
            "Get if the collision set is empty.")
        .def("clear", &ESPCollisions::clear, "Clear the collision set.")
        .def(
            "to_string", &ESPCollisions::to_string, py::arg("mesh"),
            py::arg("vertices"), py::arg("param"))
        .def(
            "n_candidates", &ESPCollisions::n_candidates,
            "Get the number of candidates.");
}

void define_normal_collisions(py::module_& m)
{
    py::class_<NormalCollisions> normal_collisions(m, "NormalCollisions");

    py::enum_<NormalCollisions::CollisionSetType>(
        normal_collisions, "CollisionSetType")
        .value(
            "IPC", NormalCollisions::CollisionSetType::IPC,
            "IPC set type, which uses the original formulation described in [Li et al. 2020].")
        .value(
            "IMPROVED_MAX_APPROX",
            NormalCollisions::CollisionSetType::IMPROVED_MAX_APPROX,
            "Improved max approximation set type, which uses the improved max approximation formulation described in [Li et al. 2023].")
        .value(
            "OGC", NormalCollisions::CollisionSetType::OGC,
            "Offset Geometric Contact set type, which uses the formulation described in [Chen et al. 2025].")
        .export_values();

    normal_collisions.def(py::init())
        .def(
            "build",
            py::overload_cast<
                const CollisionMesh&, Eigen::ConstRef<Eigen::MatrixXd>,
                const double, const std::optional<double>, BroadPhase*>(
                &NormalCollisions::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of collisions used to compute the barrier potential.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.
                dhat: The activation distance of the barrier.
                dmin: Deprecated: give the mesh a thickness (CollisionMesh.set_thickness) instead. If given, every collision keeps this minimum distance and the mesh's thickness is ignored; otherwise each keeps its two primitives' thicknesses.
                broad_phase: Broad-phase to use.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "dhat"_a, "dmin"_a = py::none(),
            "broad_phase"_a = nullptr)
        .def(
            "build",
            py::overload_cast<
                const CollisionMesh&, Eigen::ConstRef<Eigen::MatrixXd>,
                const BroadPhase::DistanceFilter&, BroadPhase*>(
                &NormalCollisions::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of collisions used to compute the barrier potential, culling candidates by their exact distance.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.
                distance_filter: The activation distance (dhat), minimum distance (dmin), and margin of the culling (see BroadPhase.DistanceFilter). A zero dmin defers to the mesh's thickness.
                broad_phase: Broad-phase to use. Raises if it cannot apply the filter (only LBVH can).

            Note:
                A mesh with per-primitive thicknesses is built without the filter, and a warning is logged.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a, "distance_filter"_a,
            "broad_phase"_a = nullptr)
        .def(
            "build",
            py::overload_cast<
                const Candidates&, const CollisionMesh&,
                Eigen::ConstRef<Eigen::MatrixXd>, const double,
                const std::optional<double>>(&NormalCollisions::build),
            R"ipc_Qu8mg5v7(
            Initialize the set of collisions used to compute the barrier potential.

            Parameters:
                candidates: Distance candidates from which the collision set is built.
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.
                dhat: The activation distance of the barrier.
                dmin: Deprecated: give the mesh a thickness (CollisionMesh.set_thickness) instead. If given, every collision keeps this minimum distance and the mesh's thickness is ignored; otherwise each keeps its two primitives' thicknesses.

            Raises:
                ValueError: In 3D, if the candidates were built with all_types=True.
            )ipc_Qu8mg5v7",
            "candidates"_a, "mesh"_a, "vertices"_a, "dhat"_a,
            "dmin"_a = py::none())
        .def(
            "compute_minimum_distance",
            &NormalCollisions::compute_minimum_distance,
            R"ipc_Qu8mg5v7(
            Computes the minimum distance between any non-adjacent elements.

            Parameters:
                mesh: The collision mesh.
                vertices: Vertices of the collision mesh.

            Returns:
                The minimum distance between any non-adjacent elements.
            )ipc_Qu8mg5v7",
            "mesh"_a, "vertices"_a)
        .def(
            "__len__", &NormalCollisions::size, "Get the number of collisions.")
        .def(
            "empty", &NormalCollisions::empty,
            "Get if the collision set are empty.")
        .def("clear", &NormalCollisions::clear, "Clear the collision set.")
        .def(
            "__getitem__",
            [](NormalCollisions& self, size_t i) -> NormalCollision& {
                return self[i];
            },
            py::return_value_policy::reference,
            R"ipc_Qu8mg5v7(
            Get a reference to collision at index i.

            Parameters:
                i: The index of the collision.

            Returns:
                A reference to the collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def(
            "is_vertex_vertex", &NormalCollisions::is_vertex_vertex,
            R"ipc_Qu8mg5v7(
            Get if the collision at i is a vertex-vertex collision.

            Parameters:
                i: The index of the collision.

            Returns:
                If the collision at i is a vertex-vertex collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def(
            "is_edge_vertex", &NormalCollisions::is_edge_vertex,
            R"ipc_Qu8mg5v7(
            Get if the collision at i is an edge-vertex collision.

            Parameters:
                i: The index of the collision.

            Returns:
                If the collision at i is an edge-vertex collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def(
            "is_edge_edge", &NormalCollisions::is_edge_edge,
            R"ipc_Qu8mg5v7(
            Get if the collision at i is an edge-edge collision.

            Parameters:
                i: The index of the collision.

            Returns:
                If the collision at i is an edge-edge collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def(
            "is_face_vertex", &NormalCollisions::is_face_vertex,
            R"ipc_Qu8mg5v7(
            Get if the collision at i is an face-vertex collision.

            Parameters:
                i: The index of the collision.

            Returns:
                If the collision at i is an face-vertex collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def(
            "is_plane_vertex", &NormalCollisions::is_plane_vertex,
            R"ipc_Qu8mg5v7(
            Get if the collision at i is an plane-vertex collision.

            Parameters:
                i: The index of the collision.

            Returns:
                If the collision at i is an plane-vertex collision.
            )ipc_Qu8mg5v7",
            "i"_a)
        .def("__str__", &NormalCollisions::to_string, "mesh"_a, "vertices"_a)
        .def_property(
            "use_area_weighting", &NormalCollisions::use_area_weighting,
            &NormalCollisions::set_use_area_weighting,
            "If the NormalCollisions should use the convergent formulation.")
        .def_property(
            "collision_set_type", &NormalCollisions::collision_set_type,
            &NormalCollisions::set_collision_set_type,
            R"ipc_Qu8mg5v7(
            The type of collision set to use.

            This can be either:
              - IPC (Implicit Potential Collisions)
              - IMPROVED_MAX_APPROX (Improved Max Approximation)
              - OGC (Offset Geometric Contact)
            )ipc_Qu8mg5v7")
        .def_property(
            "enable_shape_derivatives",
            &NormalCollisions::enable_shape_derivatives,
            &NormalCollisions::set_enable_shape_derivatives,
            "If the NormalCollisions are using the convergent formulation.")
        .def_readwrite("vv_collisions", &NormalCollisions::vv_collisions)
        .def_readwrite("ev_collisions", &NormalCollisions::ev_collisions)
        .def_readwrite("ee_collisions", &NormalCollisions::ee_collisions)
        .def_readwrite("fv_collisions", &NormalCollisions::fv_collisions)
        .def_readwrite("pv_collisions", &NormalCollisions::pv_collisions);

    py::class_<GCPCollision>(m, "GCPCollision2")
        .def("n_dofs", &GCPCollision::n_dofs, "Get the degree of freedom")
        .def(
            "__call__", &GCPCollision::operator(),
            R"ipc_Qu8mg5v7(
            Compute the potential.

            Parameters:
                positions: The vertex positions.
                params: The parameters.

            Returns:
                The potential (not scaled by the barrier stiffness) of this collision pair.
            )ipc_Qu8mg5v7",
            "positions"_a, "params"_a)
        .def(
            "__getitem__",
            [](GCPCollision& self, size_t i) -> long { return self[i]; },
            R"ipc_Qu8mg5v7(
            Get primitive id.

            Parameters:
                i: 0 or 1.

            Returns:
                The index of the primitive.
            )ipc_Qu8mg5v7",
            "i"_a);

    define_smooth_collision_template<
        GCPCollisionTemplate<Edge2, Point2>, GCPCollision>(
        m, "Edge2Point2Collision");
    define_smooth_collision_template<
        GCPCollisionTemplate<Point2, Point2>, GCPCollision>(
        m, "Point2Point2Collision");

    define_smooth_collisions(m, "GCPCollisions");

    define_esp_collisions(m);
}
