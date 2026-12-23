#include <common.hpp>
#include <bindings.hpp>

#include <map>
#include <string>

#ifdef IPCTK_WITH_DEMO
// Defined in demo/python/simulator.cpp
void define_simulator(py::module_& m);
#endif

// We build this extension as ipctk._ipctk and wrap it in a pure-Python ipctk
// package (python/ipctk/), which checks the CPU before loading it and can
// also ship Python modules such as ipctk.demo.rigid.
PYBIND11_MODULE(_ipctk, m)
{
    // py::options options;
    // options.disable_function_signatures();

    m.doc() = "IPC Toolkit";

    // pybind11 names every class, function, and submodule after the module's
    // __name__. We present ourselves as "ipctk" while defining them so users
    // see ipctk.Foo instead of ipctk._ipctk.Foo in reprs, pickles, and the
    // docs. This also registers the submodules in sys.modules under their
    // public names (e.g., ipctk.filib), so `from ipctk.filib import Interval`
    // keeps working. We restore the real name at the end of this function.
    const py::object module_name = m.attr("__name__");
    m.attr("__name__") = "ipctk";

    // define these early because they are used in other definitions
    define_eigen_ext(m);
    define_narrow_phase_ccd(m);
    define_tight_inclusion_ccd(m);

    // adhesion
    define_adhesion(m);

    // barrier
    define_barrier(m);
    define_barrier_force_magnitude(m);
    define_adaptive_stiffness(m);

    // broad_phase
    define_aabb(m);
    define_broad_phase(m);
    define_brute_force(m);
    define_hash_grid(m);
    define_lbvh(m);
    define_spatial_hash(m);
    define_sweep_and_prune(m);
    define_sweep_and_tiniest_queue(m);
    define_voxel_size_heuristic(m);

    // GPU implementations, mirroring the C++ ipc::cuda namespace. The submodule
    // always exists, as does is_available(); its classes are defined only in
    // CUDA builds.
    py::module_ cuda = m.def_submodule(
        "cuda", "GPU (CUDA) implementations; populated only in CUDA builds.");
    define_cuda_is_available(cuda);
    define_cuda_lbvh(cuda);

    // We define the collision mesh and ESP parameters early because many
    // signatures below take them. Otherwise, pybind11 falls back to the C++
    // names (e.g., ipc::CollisionMesh) in the generated Python signatures,
    // which the docs can't parse.
    define_collision_mesh(m);
    define_esp_parameters(m);

    // candidates
    define_candidates(m);
    define_collision_stencil(m);
    define_edge_edge_candidate(m);
    define_edge_face_candidate(m);
    define_edge_vertex_candidate(m);
    define_face_face_candidate(m);
    define_face_vertex_candidate(m);
    define_plane_vertex_candidate(m);
    define_vertex_vertex_candidate(m);

    // ccd
    define_ccd_aabb(m);
    define_check_initial_distance(m);
    define_inexact_point_edge(m);
    define_point_static_plane(m);
    define_inexact_ccd(m);
    define_additive_ccd(m);
    define_nonlinear_ccd(m);

    // collisions/normal
    define_distance_type(m); // define early because it is used next
    define_normal_collision(m);
    define_normal_collisions(m);
    define_edge_edge_normal_collision(m);
    define_edge_vertex_normal_collision(m);
    define_face_vertex_normal_collision(m);
    define_plane_vertex_normal_collision(m);
    define_vertex_vertex_normal_collision(m);

    // tangent
    define_closest_point(m);
    define_relative_velocity(m);
    define_tangent_basis(m);

    // collisions/tangential
    define_tangential_collision(m);
    define_tangential_collisions(m);
    define_edge_edge_tangential_collision(m);
    define_edge_vertex_tangential_collision(m);
    define_face_vertex_tangential_collision(m);
    define_plane_vertex_tangential_collision(m);
    define_vertex_vertex_tangential_collision(m);

    // distance
    define_edge_edge_mollifier(m);
    define_edge_edge_distance(m);
    define_line_line_distance(m);
    define_point_edge_distance(m);
    define_point_line_distance(m);
    define_point_point_distance(m);
    define_point_plane_distance(m);
    define_point_triangle_distance(m);
    define_signed_distance(m);

    // friction
    define_smooth_friction_mollifier(m);
    define_smooth_mu(m);

    define_smooth_potential(m);
    define_esp_potential(m);

    // geometry
    define_angle(m);
    define_area(m);
    define_intersection(m);
    define_normal(m);

    // math
    define_interval(m);

    // ogc
    py::module_ ogc =
        m.def_submodule("ogc", "Offset Geometric Contact (OGC) helpers");
    define_feasible_region(ogc);
    define_trust_region(ogc);

    // potentials
    define_normal_potential(m); // define early because it is used next
    define_barrier_potential(m);
    define_normal_adhesion_potential(m);
    define_tangential_potential(m);
    define_friction_potential(m);
    define_tangential_adhesion_potential(m);

    // utils
    define_hessian_assembler(m);
    define_logger(m);
    define_profiler(m);
    define_thread_limiter(m);
    define_vertex_to_min_edge(m);
    define_world_bbox_diagonal_length(m);

    // root
    define_ipc(m);

    // dynamics
    define_rigid_bodies(m); // must precede the others (binds Pose/RigidBodies)
    define_affine_joints(m);

#ifdef IPCTK_WITH_DEMO
    // demo simulator (demo/)
    py::module_ demo = m.def_submodule(
        "demo",
        "Demo body-dynamics simulator built from IPC Toolkit components");
    define_simulator(demo);
#endif

    // Deprecated names from before the smooth_contact -> gcp rename. We resolve
    // them in a module-level __getattr__ (PEP 562) instead of plain aliases, so
    // using an old name raises a DeprecationWarning. Python only calls this
    // for names the module does not define, so every other lookup is
    // unaffected.
    m.def("__getattr__", [](const std::string& name) -> py::object {
        static const std::map<std::string, std::string> renamed = {
            { "SmoothCollision2", "GCPCollision2" },
            { "SmoothCollisions", "GCPCollisions" },
            { "SmoothContactParameters", "GCPParameters" },
            { "SmoothContactPotential", "GCPPotential" },
        };
        const auto it = renamed.find(name);
        if (it == renamed.end()) {
            throw py::attribute_error(
                "module 'ipctk' has no attribute '" + name + "'");
        }
        const std::string message = "ipctk." + it->first
            + " is deprecated. Use ipctk." + it->second + " instead.";
        // A stack level of 1 points at the caller's line, since this function
        // has no Python frame of its own.
        if (PyErr_WarnEx(PyExc_DeprecationWarning, message.c_str(), 1) < 0) {
            throw py::error_already_set(); // warnings configured as errors
        }
        return py::module_::import("ipctk").attr(it->second.c_str());
    });

    m.attr("__name__") = module_name;
}
