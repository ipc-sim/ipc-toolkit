Rigid and Affine Body Dynamics
==============================

The toolkit can simulate bodies that move as a single unit instead of deforming like a finite element mesh. It supports two models:

* **Rigid bodies**, following Rigid IPC :cite:t:`Ferguson2021RigidIPC`. Each body has 6 degrees of freedom (DOFs) in 3D: a position and a rotation vector. Bodies never deform, and CCD follows their curved trajectories (see :doc:`nonlinear_ccd`).
* **Affine bodies**, following Affine Body Dynamics (ABD) `[Lan et al. 2022] <https://doi.org/10.1145/3528223.3530064>`__. Each body has 12 DOFs in 3D: a position and a :math:`3 \times 3` matrix :math:`A`. A stiff penalty keeps :math:`A` close to a rotation, and each Newton step moves the vertices along straight lines, so we can use ordinary CCD. Affine bodies also support :ref:`joints <dynamics-joints>`.

Both models run the same code. We write the body terms (inertia, gravity and other forces, orthogonality, and so on) once in affine coordinates :math:`y = [p; \operatorname{vec}(A)]`. For rigid bodies, :cpp:class:`ipc::dynamics::RigidToAffine` maps the DOFs :math:`[p; \theta]` to :math:`A = R(\theta)` and applies the chain rule, while :cpp:class:`ipc::dynamics::AffineToAffine` is the identity.

.. note::
    The library only provides the math: potentials, the change of variables, time integration (:cpp:class:`ipc::dynamics::BDF`), and CCD. It does not include a solver. The **demo simulator** (``ipc_toolkit_demo``) combines these parts with `PolySolve <https://github.com/polyfem/polysolve>`_'s Newton solver into a complete stepping loop. This tutorial uses it. Everything in the demo uses public library components, so you can copy it as a starting point for your own simulator.

Dropping a Cube
---------------

The demo is opt-in: enable it with the CMake option ``IPC_TOOLKIT_BUILD_DEMO`` (``pip`` builds already do). The Python bindings expose it as ``ipctk.demo``. Given a triangle mesh with vertices ``V``, edges ``E``, and faces ``F``, the following code drops a cube onto the ground:

.. md-tab-set::

    .. md-tab-item:: C++

        .. literalinclude:: ../../../tests/src/tests/demo/test_tutorial.cpp
            :language: c++
            :start-after: // BEGIN_DROP_A_CUBE
            :end-before: // END_DROP_A_CUBE
            :dedent: 4

    .. md-tab-item:: Python

        .. literalinclude:: ../../../python/tests/test_dynamics.py
            :language: python
            :start-after: # BEGIN_DROP_A_CUBE
            :end-before: # END_DROP_A_CUBE
            :dedent: 8

Let's walk through it:

#. :cpp:func:`ipc::rigid::RigidBodies::build_from_meshes` takes one mesh per body, along with a density and an initial pose for each. It re-centers each body on its center of mass and computes its mass properties. All the bodies live in one :cpp:class:`ipc::CollisionMesh`, so the toolkit's collision, friction, and adhesion potentials work on them unchanged.
#. ``planes`` holds infinite planes. They collide like any other surface but never move.
#. ``Simulator::Settings`` collects the simulation parameters. The defaults give a good first result: gravity is :math:`(0, -9.81, 0)`, the barrier activation distance ``dhat`` is 1 mm, and the time integrator is implicit Euler (``bdf_order = 1``).
#. ``Simulator::run`` steps the simulation to ``t_end``. Use ``step`` to advance one step at a time instead.
#. ``rigid_poses`` returns the current pose of every body. Pass the poses to ``RigidBodies::vertices`` to get world-space vertices, or use ``rigid_pose_history`` for every step.

.. note::
    A 3D triangle mesh that is open or encloses no volume (e.g., a sheet or a bowl modeled as a single surface) is weighed as a shell that is :cpp:var:`ipc::rigid::SHELL_THICKNESS` (1 mm) thick. To model a shell of thickness :math:`h` meters, scale the body's density by :math:`h / 10^{-3}`.

Choosing the Model
------------------

The only change needed to simulate affine bodies is ``settings.body_dynamics``, which the code above already sets (``RIGID`` or ``AFFINE``). Here is how they differ:

.. list-table::
    :header-rows: 1

    * -
      - Rigid
      - Affine
    * - DOFs per body (3D / 2D)
      - 6 / 3
      - 12 / 6
    * - CCD
      - Nonlinear, along curved trajectories
      - Linear
    * - Shape
      - Exactly rigid
      - Nearly rigid; stretching is possible but penalized by ``orthogonality_stiffness``
    * - Joints
      - No
      - Yes

Friction and Kinematic Bodies
-----------------------------

Set ``settings.friction_coefficient`` above zero to enable lagged friction :cite:p:`Ferguson2021RigidIPC`. ``friction_iterations`` controls how many times the friction is re-lagged per step.

Each body also has a type, ``RigidBody::Type``, which defaults to ``DYNAMIC``. A ``STATIC`` body never moves but still collides. A ``KINEMATIC`` body follows a prescribed motion, and pushes dynamic bodies out of the way. Set the type before you build the simulator:

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            (*bodies)[0].set_type(rigid::RigidBody::Type::STATIC);

    .. md-tab-item:: Python

        .. code-block:: python

            bodies[0].type = ipctk.RigidBody.Type.STATIC

A kinematic body moves with its initial velocity by default. To script its motion, attach a ``KinematicDriver`` with ``Simulator::set_kinematic_driver``. A driver can also have a drive time, after which the body becomes static.

You can also fix individual DOFs of a dynamic body with the ``is_dof_fixed`` mask of ``build_from_meshes``.

.. _dynamics-joints:

Joints
------

Affine bodies can be connected with linear equality constraints on their DOFs, as in :cite:t:`Chen2022Unified` (§4.1). You add them to an :cpp:class:`ipc::affine::JointConstraints`. Pass the constraints to the ``Simulator`` constructor, and it enforces them exactly by a change of variables to a reduced set of coordinates. See ``python/examples/joints.py`` for a double pendulum. A joint cannot reference a static, kinematic, or partially fixed body; to attach a body to the world, use ``add_fixed_point`` or ``add_fixed_body``.

Joints are linear because a material point of an affine body is linear in the body's DOFs. A point with rest coordinates :math:`\bar{x}` on body :math:`i` is at

.. math::
    w_i(\bar{x}) = A_i \bar{x} + p_i.

You give the anchor points in world space at the initial configuration, and we convert each one to the rest coordinates of the bodies it touches. Every joint then adds rows to one linear system :math:`C y = s`. Before the first step, Gaussian elimination with column pivoting turns this system into the change of variables :math:`y = U z`, where the first entries of :math:`z` are fixed, one per row. The solver only moves the rest, so the joints hold exactly at every Newton iteration. Redundant joints leave a row with no pivot, which raises an error.

We can picture each affine body as a single *virtual tetrahedron*, as in the ABD paper `[Lan et al. 2022, §5.4] <https://doi.org/10.1145/3528223.3530064>`__. Its four vertices determine :math:`p` and :math:`A`, and we are free to place them anywhere in the body's rest space, so we put vertices at the anchor points. Each joint then fixes or ties together some vertices, as the Implementation column shows.

The orange dots are the anchor points, and the hollow circles are vertices that stay free. :math:`v_k^a` is vertex :math:`k` of body :math:`a`'s tetrahedron, and :math:`v_k^0` is its initial world position. Row counts are for 3D, with 2D (where the tetrahedron is a triangle) in parentheses.

.. list-table::
    :header-rows: 1
    :widths: 30 35 35

    * - Joint
      - Diagram
      - Implementation
    * - ``add_point_connection``

        Glues a point of body A to a point of body B. Both bodies can still rotate about it.
      - .. image:: /_static/img/joints/point_connection.svg
           :alt: Two bodies sharing one point, about which they rotate
           :width: 240px
      - .. image:: /_static/img/joints/point_connection_tet.svg
           :alt: Two virtual tetrahedra sharing the vertex v1
           :width: 240px

        .. math::
            v_1^a = v_1^b

        The two tetrahedra share one vertex: 3 (2) rows.
    * - ``add_fixed_point``

        Pins one point of a body to the world. The body can swing about it.
      - .. image:: /_static/img/joints/fixed_point.svg
           :alt: A bar pinned at its top to the world, swinging like a pendulum
           :width: 240px
      - .. image:: /_static/img/joints/fixed_point_tet.svg
           :alt: A virtual tetrahedron with the vertex v1 fixed
           :width: 240px

        .. math::
            v_1 = v_1^0

        One vertex is fixed: 3 (2) rows.
    * - ``add_hinge``

        Connects two bodies at two points, so they can only rotate relative to each other about the axis through them (3D only).
      - .. image:: /_static/img/joints/hinge.svg
           :alt: Two plates joined along an axis through the points p0 and p1
           :width: 240px
      - .. image:: /_static/img/joints/hinge_tet.svg
           :alt: Two virtual tetrahedra sharing the edge from v1 to v2
           :width: 240px

        .. math::
            v_1^a = v_1^b, \quad v_2^a = v_2^b

        The two tetrahedra share the edge on the axis: 6 rows. A rigid hinge needs only 5. The sixth keeps the length of that edge the same on both bodies, which nearly rigid bodies satisfy anyway.
    * - ``add_sliding_plane``

        Keeps one point of a body in a plane with normal n. The point can slide within the plane, and the body can rotate about it.
      - .. image:: /_static/img/joints/sliding_plane.svg
           :alt: A body with one corner sliding in a plane
           :width: 240px
      - .. image:: /_static/img/joints/sliding_plane_tet.svg
           :alt: A virtual tetrahedron with the vertex v1 in a plane
           :width: 240px

        .. math::
            n \cdot v_1 = n \cdot v_1^0

        One vertex stays in the plane: 1 (1) row.
    * - ``add_fixed_body``

        Fixes every degree of freedom, so the body cannot move or deform.
      - .. image:: /_static/img/joints/fixed_body.svg
           :alt: A body with all of its corners fixed to the world
           :width: 240px
      - .. image:: /_static/img/joints/fixed_body_tet.svg
           :alt: A virtual tetrahedron with all four vertices fixed
           :width: 240px

        .. math::
            v_i = v_i^0, \quad i = 1, \dots, 4

        All four vertices are fixed: 12 (6) rows.

We never build these tetrahedra in code. A vertex at rest coordinates :math:`\bar{x}_k` is at :math:`v_k = A \bar{x}_k + p`, which is linear in :math:`[p; \operatorname{vec}(A)]`, so we write each constraint on the DOFs directly and eliminate the constraints as in :cite:t:`Chen2022Unified`.

Reading and Writing Scenes
--------------------------

When the toolkit is built with ``IPC_TOOLKIT_WITH_GLTF=ON`` (the default when the demo is enabled), you can load a scene from a glTF file and save a simulation as an animation:

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            #include <ipc/io/read_gltf.hpp>
            #include <ipc/io/write_gltf.hpp>

            auto [bodies, poses] = rigid::read_gltf("scene.glb", /*convert_planes=*/true);
            // ... build a Simulator and run it ...
            rigid::write_gltf("animation.glb", *bodies, sim.rigid_pose_history(), dt);

    .. md-tab-item:: Python

        .. code-block:: python

            bodies, poses = ipctk.read_gltf("scene.glb", convert_planes=True)
            # ... build a Simulator and run it ...
            ipctk.write_gltf("animation.glb", bodies, sim.rigid_pose_history, dt)

Each mesh node becomes a body. ``convert_planes`` turns any square made of two coplanar triangles (rectangles are not converted) into an infinite plane, which is a convenient way to author the ground. The file only holds geometry: set densities, body types, and initial velocities in code. The interactive viewer does all of this:

.. code-block:: sh

    pip install ".[demo]"         # from the root of the repository
    ipctk-rigid scene.glb         # or: python -m ipctk.demo.rigid scene.glb

.. tip::
    PolySolve logs through its own logger, separate from the toolkit's. Use ``Settings.solver_log_level`` to control its verbosity.

Going Further
-------------

* To build your own stepping loop, combine :cpp:class:`ipc::dynamics::BodyPotentials` (sums the body terms and applies the chain rule once), :cpp:class:`ipc::dynamics::BDF` (time integration), the barrier and friction potentials, and a solver of your choice. See the :doc:`../cpp-api/dynamics` and :doc:`../cpp-api/rigid_bodies` API pages.
