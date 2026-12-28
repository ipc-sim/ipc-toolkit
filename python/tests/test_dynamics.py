import numpy as np
from find_ipctk import ipctk
from utils import load_mesh


def assert_raises(error, function):
    try:
        function()
    except error:
        return
    raise AssertionError(f"expected {error.__name__}")


def test_dropped_cube_comes_to_rest_on_the_ground():
    if not hasattr(ipctk, "demo"):
        return  # The demo simulator is not part of this build.

    # A unit cube centered at the origin with vertices V, edges E, and faces F.
    V, E, F = load_mesh("cube.ply")

    for body_dynamics in (
        ipctk.demo.Simulator.BodyDynamics.RIGID,
        ipctk.demo.Simulator.BodyDynamics.AFFINE,
    ):
        # BEGIN_DROP_A_CUBE
        # Hold the cube 0.5 m above the ground (its center is at y = 1).
        poses = ipctk.Poses([ipctk.Pose(np.array([0.0, 1.0, 0.0]), np.zeros(3))])

        bodies = ipctk.RigidBodies(
            rest_positions=[V],
            edges=[E],
            faces=[F],
            densities=[1000.0],
            initial_poses=poses,
        )

        # The ground is the plane y = 0. `planes` returns a copy, so we assign
        # the whole list.
        bodies.planes = [ipctk.Hyperplane(np.array([0.0, 1.0, 0.0]), np.zeros(3))]

        settings = ipctk.demo.Simulator.Settings()
        settings.body_dynamics = body_dynamics  # RIGID or AFFINE

        sim = ipctk.demo.Simulator(bodies, poses, dt=0.01, settings=settings)
        success = sim.run(0.6)

        final_poses = sim.rigid_poses
        # END_DROP_A_CUBE

        assert success

        # The cube has landed: it is on the ground (not through it), and it has
        # fallen at least most of the way down.
        height = final_poses[0].position[1]
        assert height >= 0.5 - 1e-8
        assert height < 0.6


def test_out_of_range_body_indices_raise():
    V, E, F = load_mesh("cube.ply")
    poses = ipctk.Poses([ipctk.Pose(np.zeros(3), np.zeros(3))])
    bodies = ipctk.RigidBodies([V], [E], [F], [1000.0], poses)

    # Iteration must stop after the last body.
    assert len([body for body in bodies]) == 1

    assert_raises(IndexError, lambda: bodies[1])
    assert_raises(IndexError, lambda: bodies.body_name(1))
    assert_raises(IndexError, lambda: bodies.vertex_to_body(len(V)))

    if hasattr(ipctk, "demo"):
        sim = ipctk.demo.Simulator(bodies, poses, dt=0.01)
        driver = ipctk.demo.KinematicDriver.velocity_driven()
        assert_raises(IndexError, lambda: sim.set_kinematic_driver(1, driver))


def test_rigid_demo_exits_on_an_unreadable_scene():
    if not hasattr(ipctk, "read_gltf"):
        return  # glTF support is not part of this build.
    try:
        from ipctk.demo import rigid
    except ImportError:
        return  # The demo's optional dependencies are not installed.

    assert_raises(SystemExit, lambda: rigid.load_gltf_scene("missing.glb", {}))
