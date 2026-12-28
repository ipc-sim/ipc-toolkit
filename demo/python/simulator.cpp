#include <ipc/collisions/normal/normal_collisions.hpp>
#include <ipc/dynamics/affine/joints.hpp>
#include <ipc/dynamics/rigid/rigid_bodies.hpp>

#include <common.hpp>
#include <pybind11/stl_bind.h>
#include <pybind11_json/pybind11_json.hpp>
#include <simulator.hpp>

namespace py = pybind11;
using namespace ipc;
using namespace ipc::dynamics;
using namespace ipc::demo;

// Match the opaque declaration in dynamics/rigid/bodies.cpp so the bound
// "Poses" class is used consistently across translation units.
PYBIND11_MAKE_OPAQUE(std::vector<rigid::Pose>)

void define_simulator(py::module_& m)
{
    py::class_<KinematicDriver>(m, "KinematicDriver", R"ipc_Qu8mg5v7(
         Drives a KINEMATIC rigid body to a per-step target pose.

         Either follows a scripted sequence of absolute poses (one per step)
         or, with no script, integrates the body's prescribed velocity. After
         an optional maximum drive time the body converts to STATIC.
         )ipc_Qu8mg5v7")
        .def_static(
            "velocity_driven", &KinematicDriver::velocity_driven,
            "max_time"_a = std::numeric_limits<double>::infinity(),
            "A velocity-driven driver (target integrated from the body's "
            "prescribed velocity each step).")
        .def_static(
            "scripted",
            [](const std::vector<rigid::Pose>& poses, const double max_time) {
                return KinematicDriver::scripted(
                    std::deque<rigid::Pose>(poses.begin(), poses.end()),
                    max_time);
            },
            "poses"_a, "max_time"_a = std::numeric_limits<double>::infinity(),
            "A scripted driver (target is the front pose, advanced per step).")
        .def_property_readonly("max_time", &KinematicDriver::max_time)
        .def_property_readonly("is_scripted", &KinematicDriver::is_scripted);

    py::class_<Simulator> simulator(m, "Simulator", R"ipc_Qu8mg5v7(
         Body dynamics simulator with a rigid/affine toggle.

         The dynamics model is selected by Settings.body_dynamics:
         RIGID [Ferguson et al. 2021] or AFFINE [Lan et al. 2022] (which also
         supports linear equality joint constraints [Chen et al. 2022]).
         )ipc_Qu8mg5v7");

    py::enum_<Simulator::BodyDynamics>(
        simulator, "BodyDynamics",
        "The dynamics model used to simulate the bodies.")
        .value(
            "RIGID", Simulator::BodyDynamics::RIGID,
            "Rigid body dynamics [Ferguson et al. 2021]: 6-DOF per body with "
            "curved-trajectory (nonlinear) CCD.")
        .value(
            "AFFINE", Simulator::BodyDynamics::AFFINE,
            "Affine body dynamics [Lan et al. 2022]: 12-DOF per body with a "
            "stiff orthogonality potential and linear CCD.")
        .export_values();

    py::class_<Simulator::FrictionPair>(
        simulator, "FrictionPair",
        "A coefficient of friction for the contacts between two specific "
        "bodies, overriding Settings.friction_coefficient.")
        .def(
            py::init([](size_t body0, size_t body1, double coefficient) {
                return Simulator::FrictionPair { body0, body1, coefficient };
            }),
            "body0"_a, "body1"_a, "coefficient"_a)
        .def_readwrite("body0", &Simulator::FrictionPair::body0)
        .def_readwrite("body1", &Simulator::FrictionPair::body1)
        .def_readwrite("coefficient", &Simulator::FrictionPair::coefficient);

    py::class_<Simulator::Settings>(simulator, "Settings")
        .def(py::init<>())
        .def_readwrite(
            "body_dynamics", &Simulator::Settings::body_dynamics,
            "The dynamics model used for all bodies (RIGID or AFFINE).")
        .def_readwrite(
            "bdf_order", &Simulator::Settings::bdf_order,
            "Order of the BDF time integrator (1 <= n <= 6; 1 is implicit "
            "Euler). The effective order ramps up from 1 over the first n "
            "steps.")
        .def_readwrite(
            "dhat", &Simulator::Settings::dhat, "Barrier activation distance.")
        .def_readwrite(
            "minimum_separation_distance",
            &Simulator::Settings::minimum_separation_distance,
            "The barrier keeps bodies at least this far apart (0 lets them "
            "come arbitrarily close).")
        .def_readwrite(
            "gravity", &Simulator::Settings::gravity,
            "Gravitational acceleration.")
        .def_readwrite(
            "min_barrier_stiffness_scale",
            &Simulator::Settings::min_barrier_stiffness_scale,
            "Scale used to premultiply the minimum barrier stiffness.")
        .def_readwrite(
            "dhat_epsilon_scale", &Simulator::Settings::dhat_epsilon_scale,
            "The barrier stiffness adapts when the minimum distance falls "
            "below this fraction of the bounding box diagonal.")
        .def_readwrite(
            "friction_coefficient", &Simulator::Settings::friction_coefficient,
            "Coefficient of friction (0 disables friction).")
        .def_readwrite(
            "friction_pairs", &Simulator::Settings::friction_pairs,
            "Per-pair coefficients of friction (a list of FrictionPair). "
            "Contacts between the two bodies of a pair use its coefficient "
            "instead of friction_coefficient; contacts with an analytic plane "
            "always use friction_coefficient. This returns a copy, so assign "
            "the whole list rather than appending to it.")
        .def_readwrite(
            "static_friction_speed_bound",
            &Simulator::Settings::static_friction_speed_bound,
            "Smooth friction mollifier speed bound eps_v (m/s): sliding "
            "speeds below this are treated as static.")
        .def_readwrite(
            "friction_iterations", &Simulator::Settings::friction_iterations,
            "Friction lagging iterations: 0 disables friction; > 0 caps the "
            "number of solves per step (1 = a single lagged solve); < 0 "
            "iterates until the momentum balance converges (up to "
            "max_outer_iterations).")
        .def_readwrite(
            "momentum_balance_tol", &Simulator::Settings::momentum_balance_tol,
            "Friction lagging stops once the momentum balance falls below "
            "this times the bounding box diagonal.")
        .def_readwrite(
            "max_outer_iterations", &Simulator::Settings::max_outer_iterations,
            "Hard cap on the outer (friction-lagging / augmented Lagrangian) "
            "solves per step.")
        .def_readwrite(
            "al_initial_penalty", &Simulator::Settings::al_initial_penalty,
            "Initial penalty of the kinematic-body augmented Lagrangian, "
            "relative to the body's inertia (reset each step, as are the "
            "multipliers).")
        .def_readwrite(
            "al_max_penalty", &Simulator::Settings::al_max_penalty,
            "Maximum AL penalty (stop doubling).")
        .def_readwrite(
            "al_satisfied_progress",
            &Simulator::Settings::al_satisfied_progress,
            "AL progress at which a channel is satisfied (DOFs freeze).")
        .def_readwrite(
            "al_stall_progress", &Simulator::Settings::al_stall_progress,
            "AL progress below which the penalty doubles (otherwise the "
            "multipliers update).")
        .def_readwrite(
            "orthogonality_stiffness",
            &Simulator::Settings::orthogonality_stiffness,
            "Stiffness of the orthogonality potential (affine mode only).")
        .def_readwrite(
            "use_area_weighting", &Simulator::Settings::use_area_weighting,
            "Use area weighting for the collision set.")
        .def_readwrite(
            "abort_on_convergence_failure",
            &Simulator::Settings::abort_on_convergence_failure,
            "Stop the simulation when a step fails to converge.")
        .def_readwrite(
            "velocity_conv_tol", &Simulator::Settings::velocity_conv_tol,
            "Velocity convergence tolerance: converged when the proposed "
            "step moves every vertex slower than this x the bounding box "
            "diagonal (world space). Set <= 0 to disable.")
        .def_readwrite(
            "solver_params", &Simulator::Settings::solver_params,
            R"ipc_Qu8mg5v7(
             PolySolve nonlinear solver parameters (a dict). Entries not set
             here get the defaults of PolySolve's nonlinear-solver-spec.json.

             Note: this property returns a copy -- assign a whole dict, e.g.
             ``settings.solver_params = {**settings.solver_params, "max_iterations": 50}``.
             )ipc_Qu8mg5v7")
        .def_readwrite(
            "linear_solver_params", &Simulator::Settings::linear_solver_params,
            "PolySolve linear solver parameters (a dict; empty selects "
            "PolySolve's default Eigen solver). Returns a copy -- assign a "
            "whole dict.")
        .def_readwrite(
            "solver_log_level", &Simulator::Settings::solver_log_level,
            "Verbosity of PolySolve's own logger (separate from the "
            "toolkit's logger; info by default, which includes its error-level "
            "'Finished' reports). Raise to, e.g., ipctk.critical to silence it, "
            "or lower to ipctk.debug for per-iteration reports.");

    simulator
        .def(
            py::init<
                const std::shared_ptr<rigid::RigidBodies>&,
                const std::vector<rigid::Pose>&, const double>(),
            "bodies"_a, "initial_poses"_a, "dt"_a)
        .def(
            py::init<
                const std::shared_ptr<rigid::RigidBodies>&,
                const std::vector<rigid::Pose>&, const double,
                const Simulator::Settings&>(),
            "bodies"_a, "initial_poses"_a, "dt"_a, "settings"_a)
        .def(
            py::init<
                const std::shared_ptr<rigid::RigidBodies>&,
                const std::vector<rigid::Pose>&,
                const std::vector<rigid::Pose>&, const double,
                const Simulator::Settings&>(),
            R"ipc_Qu8mg5v7(
             Create a simulator with initial velocities.

             Parameters:
                 bodies: Bodies in the simulation.
                 initial_poses: Initial poses of the bodies.
                 initial_velocities: Initial velocities: position is the linear velocity and rotation is the world-frame angular velocity.
                 dt: Time step.
                 settings: Simulation settings.
             )ipc_Qu8mg5v7",
            "bodies"_a, "initial_poses"_a, "initial_velocities"_a, "dt"_a,
            "settings"_a = Simulator::Settings())
        .def(
            py::init<
                const std::shared_ptr<rigid::RigidBodies>&,
                const std::vector<rigid::Pose>&,
                const std::shared_ptr<affine::JointConstraints>&, const double,
                const Simulator::Settings&>(),
            R"ipc_Qu8mg5v7(
             Create a simulator with joint constraints.

             Requires settings.body_dynamics == BodyDynamics.AFFINE
             (material-point constraints are nonlinear in the rigid rotation
             vectors).
             )ipc_Qu8mg5v7",
            "bodies"_a, "initial_poses"_a, "joints"_a, "dt"_a,
            "settings"_a = Simulator::Settings())
        .def_property(
            "gravity", &Simulator::gravity, &Simulator::set_gravity,
            "Gravitational acceleration.")
        .def_property_readonly(
            "settings", &Simulator::settings, "The settings of the simulator.")
        .def(
            "run", &Simulator::run, "t_end"_a,
            py::arg_v(
                "callback", std::function<void(bool)>([](bool) { }),
                "lambda success: None"),
            R"ipc_Qu8mg5v7(
             Step the simulation until time t_end.

             Parameters:
                 t_end: Time to simulate to.
                 callback: Called after each step with whether the step succeeded.

             Returns:
                 False if the simulation was terminated (e.g., a step failed to converge).
             )ipc_Qu8mg5v7")
        .def(
            "step", &Simulator::step,
            "Take one time step. Returns False if the simulation should be "
            "terminated (e.g., the step failed to converge).")
        .def("reset", &Simulator::reset, "Reset the simulation to time t=0.")
        .def(
            "set_kinematic_driver", &Simulator::set_kinematic_driver, "body"_a,
            "driver"_a,
            "Attach a kinematic driver to a KINEMATIC body (call after "
            "construction; the body must already be KINEMATIC).")
        .def_property_readonly(
            "pose_history", &Simulator::pose_history,
            R"ipc_Qu8mg5v7(
             Get the history of (affine) poses in the simulation.

             In rigid mode the rotation part is exactly R(θ).

             Returns:
                 A list of affine poses at each time step.
             )ipc_Qu8mg5v7")
        .def_property_readonly(
            "rigid_pose_history", &Simulator::rigid_pose_history,
            R"ipc_Qu8mg5v7(
             Get the history of poses converted to rigid poses (log map).

             Exact in rigid mode (use for write_gltf); in affine mode the
             rotation part of the pose must be (numerically) a rotation
             matrix.

             Returns:
                 A list of poses at each time step.
             )ipc_Qu8mg5v7")
        .def_property_readonly(
            "poses", &Simulator::poses,
            R"ipc_Qu8mg5v7(
             Get the current (most recent) affine poses.

             O(num_bodies) -- prefer this over ``pose_history[-1]`` for
             per-frame access, which copies the entire history each call.
             )ipc_Qu8mg5v7")
        .def_property_readonly(
            "rigid_poses", &Simulator::rigid_poses,
            R"ipc_Qu8mg5v7(
             Get the current (most recent) poses as rigid poses (log map).

             O(num_bodies) -- the per-frame counterpart to
             ``rigid_pose_history``. Pass to ``RigidBodies.vertices`` for
             rendering.
             )ipc_Qu8mg5v7")
        .def_property_readonly("t", &Simulator::t, "Current simulation time.")
        .def_property_readonly(
            "num_contacts",
            [](const Simulator& sim) { return sim.normal_collisions().size(); },
            "Number of active normal (barrier) contacts at the current state.")
        .def_property_readonly(
            "last_momentum_balance", &Simulator::last_momentum_balance,
            "Momentum-balance residual of the last friction-lagging solve.");
}
