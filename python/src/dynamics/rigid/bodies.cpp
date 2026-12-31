#include <common.hpp>

#include <ipc/config.hpp>
#include <ipc/dynamics/rigid/rigid_bodies.hpp>
#ifdef IPC_TOOLKIT_WITH_GLTF
#include <ipc/io/write_gltf.hpp>
#include <ipc/io/read_gltf.hpp>
#endif

#include <pybind11/detail/common.h>
#include <pybind11/stl_bind.h>

#include <sstream>

namespace py = pybind11;
using namespace ipc;
using namespace ipc::rigid;

PYBIND11_MAKE_OPAQUE(std::vector<Pose>)

namespace {
// The C++ accessors are unchecked, so we check here. Raising IndexError from
// __getitem__ is also what ends Python's iteration over the bodies.
void check_index(const size_t index, const size_t size)
{
    if (index >= size) {
        throw py::index_error("index out of range");
    }
}
} // namespace

void define_rigid_bodies(py::module_& m)
{
    // module_local(false): stl_bind types are module-local by default, which
    // would prevent any other extension module embedding the toolkit from
    // returning Poses to Python.
    py::bind_vector<std::vector<Pose>>(m, "Poses", py::module_local(false))
        .def("__repr__", [](const std::vector<Pose>& poses) {
            std::ostringstream repr;
            repr << "Poses([";
            for (size_t i = 0; i < poses.size(); ++i) {
                repr << (i > 0 ? ", " : "")
                     << fmt::format(
                            "Pose(position={}, rotation={})", poses[i].position,
                            poses[i].rotation);
            }
            repr << "])";
            return repr.str();
        });

    py::class_<Pose>(m, "Pose")
        .def(py::init<>())
        .def(
            py::init<
                Eigen::ConstRef<VectorMax3d>, Eigen::ConstRef<VectorMax3d>>(),
            "position"_a, "rotation"_a)
        .def("rotation_matrix", &Pose::rotation_matrix)
        .def("transform_vertices", &Pose::transform_vertices, "vertices"_a)
        .def(py::self * py::self)
        .def_readwrite("position", &Pose::position)
        .def_readwrite("rotation", &Pose::rotation)
        .def("__repr__", [](const Pose& p) {
            return fmt::format(
                "Pose(position={}, rotation={})", p.position, p.rotation);
        });

    py::class_<RigidBody> rigid_body(m, "RigidBody");

    py::enum_<RigidBody::Type>(rigid_body, "Type", "How a body is simulated.")
        .value("STATIC", RigidBody::Type::STATIC, "Does not move.")
        .value(
            "KINEMATIC", RigidBody::Type::KINEMATIC,
            "Moves along a prescribed script/velocity but does not respond "
            "to forces.")
        .value(
            "DYNAMIC", RigidBody::Type::DYNAMIC,
            "Moves and responds to forces.")
        .export_values();

    rigid_body
        .def(
            py::init<
                Eigen::Ref<Eigen::MatrixXd>, Eigen::ConstRef<Eigen::MatrixXi>,
                Eigen::ConstRef<Eigen::MatrixXi>, const double, Pose&,
                const VectorMax6b&, const std::optional<VectorMax3d>&>(),
            "vertices"_a, "edges"_a, "faces"_a, "density"_a, "initial_pose"_a,
            "is_dof_fixed"_a = VectorMax6b(), "center_of_mass"_a = std::nullopt)
        .def_property_readonly("mass", &RigidBody::mass)
        .def_property_readonly("volume", &RigidBody::volume)
        .def_property(
            "density", &RigidBody::density, &RigidBody::set_density,
            "Uniform density. Setting it rescales the mass and inertia; a "
            "running Simulator picks up the change at its next step. A 3D "
            "mesh that is open or has no volume is weighed as a 1 mm shell.")
        .def_property_readonly(
            "moment_of_inertia", &RigidBody::moment_of_inertia)
        .def_property_readonly(
            "second_moment", &RigidBody::second_moment,
            "Diagonal second-moment matrix ∫ρ x̄x̄ᵀ in the principal frame.")
        .def_property_readonly(
            "principal_rotation", &RigidBody::principal_rotation,
            "Rotation from the principal axes to the input frame.")
        .def_property(
            "external_force", &RigidBody::external_force,
            &RigidBody::set_external_force,
            "Constant external force/torque (position = world force, rotation = "
            "world torque); folded into the incremental potential each step.")
        .def_property(
            "type", &RigidBody::type, &RigidBody::set_type,
            "How this body is simulated (STATIC/KINEMATIC/DYNAMIC).")
        .def_property_readonly(
            "is_dof_fixed", &RigidBody::is_dof_fixed,
            "Per-DOF fixed flags ([position | rotation]; set at "
            "construction).")
        .def(
            "convert_to_static", &RigidBody::convert_to_static,
            "Convert this body to a STATIC body (all DOF fixed). "
            "Kinematic scripting/driving lives on the demo Simulator "
            "(see ipctk.demo.KinematicDriver / Simulator.set_kinematic_driver).");

    py::class_<RigidBodies, std::shared_ptr<RigidBodies>, CollisionMesh>(
        m, "RigidBodies")
        .def(
            py::init(&RigidBodies::build_from_meshes),
            R"ipc_Qu8mg5v7(
             Build the rigid bodies from one mesh per body.

             Parameters:
                 rest_positions: Vertex positions of each body's mesh.
                 edges: Edge indices of each body's mesh.
                 faces: Face indices of each body's mesh.
                 densities: Density of each body. A 3D mesh that is open or has no volume is weighed as a 1 mm shell.
                 initial_poses: Initial pose of each body.
                 convert_planes: Turn two-triangle squares into infinite planes.
                 is_dof_fixed: Per-body fixed-DOF flags (empty means all free).
                 names: Per-body names (empty means auto-generated).
                 center_of_mass: Per-body centers of mass in the rest frame (empty means computed from the mesh).
             )ipc_Qu8mg5v7",
            "rest_positions"_a, "edges"_a, "faces"_a, "densities"_a,
            "initial_poses"_a, "convert_planes"_a = false,
            "is_dof_fixed"_a = std::vector<VectorMax6b>(),
            "names"_a = std::vector<std::string>(),
            "center_of_mass"_a = std::vector<std::optional<VectorMax3d>>())
        .def(
            "vertices",
            py::overload_cast<const std::vector<Pose>&>(
                &RigidBodies::vertices, py::const_),
            R"ipc_Qu8mg5v7(
             Compute the vertex positions from the poses of the rigid bodies.

             Parameters:
                 poses: The poses of the rigid bodies.

             Returns:
                 The vertex positions of the rigid bodies (#V × dim).
             )ipc_Qu8mg5v7",
            "poses"_a)
        .def_property_readonly("num_bodies", &RigidBodies::num_bodies)
        .def("__len__", &RigidBodies::num_bodies)
        .def(
            "__getitem__",
            [](RigidBodies& self, const size_t index) -> RigidBody& {
                check_index(index, self.num_bodies());
                return self[index];
            },
            // reference_internal: return a live reference tied to the parent's
            // lifetime so mutations (e.g. body.type = STATIC) persist.
            py::return_value_policy::reference_internal, "index"_a)
        .def(
            "vertex_to_body",
            [](const RigidBodies& self, const size_t vertex_id) {
                check_index(vertex_id, self.num_vertices());
                return self.vertex_to_body(index_t(vertex_id));
            },
            "Get the body index for a given collision-mesh vertex index.",
            "vertex_id"_a)
        .def(
            "body_name",
            [](const RigidBodies& self, const size_t index) {
                check_index(index, self.num_bodies());
                return self.body_name(index);
            },
            "Get the name of the i-th rigid body.", "index"_a)
        .def(
            "body_index", &RigidBodies::body_index,
            "Look up a rigid body index by name (None if not found).",
            "name"_a);

#ifdef IPC_TOOLKIT_WITH_GLTF
    m.def(
        "write_gltf", &rigid::write_gltf, R"ipc_Qu8mg5v7(
         Write a sequence of rigid body poses to a glTF file.

         Parameters:
             filename: The output glTF filename.
             bodies: The rigid bodies to write.
             poses: A list of poses for each timestep.
             timestep: The time interval between each pose in seconds.
             embed_buffers: Whether to embed the binary buffers in the glTF file.
             write_binary: Whether to write a binary .glb file (true) or a text .gltf file (false).
             prettyPrint: Whether to pretty-print the JSON content.

         Returns:
             True if successful, false otherwise.
         )ipc_Qu8mg5v7",
        "filename"_a, "bodies"_a, "poses"_a, "timestep"_a,
        "embed_buffers"_a = true, "write_binary"_a = true,
        "prettyPrint"_a = true);

    m.def(
        "read_gltf", &rigid::read_gltf, R"ipc_Qu8mg5v7(
         Read a rigid body scene from a glTF file and return a RigidBodies object.

         Only geometry is read: each mesh node becomes a body named after its
         node, with a default density of 1000. Set physical properties (density,
         type, external_force, ...) on the returned bodies.

         Parameters:
             filename: The input glTF filename.
             convert_planes: Whether to convert square meshes made of two coplanar triangles into infinite planes. If false, they stay regular bodies.
             is_dof_fixed: Per-DOF fixed flags ([position | rotation]) keyed by node name. These are construction-time only, since fixing rotational DOFs changes the frame the inertia is expressed in.
             center_of_mass: Prescribed centers of mass keyed by node name, in the file's world coordinates. A body's pose and rotation then refer to this point instead of its computed center of mass (exact only for STATIC and KINEMATIC bodies, whose inertia does not enter the dynamics). Construction-time only, like is_dof_fixed.

         Returns:
             A pair containing the RigidBodies object and a vector of initial poses for each body.
         )ipc_Qu8mg5v7",
        "filename"_a, "convert_planes"_a = false,
        "is_dof_fixed"_a = std::unordered_map<std::string, VectorMax6b>(),
        "center_of_mass"_a = std::unordered_map<std::string, VectorMax3d>());
#endif
}
