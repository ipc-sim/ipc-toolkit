Getting Started
===============

This tutorial will walk you through the basics of using the IPC Toolkit.

.. note::
   **Before you start:** build the toolkit for C++ (see :doc:`../build/c++`) or install the Python package with ``pip install ipctk`` (see :doc:`../build/python`).
   The examples also load a mesh from disk, which uses `libigl <https://libigl.github.io/>`__ in C++ and `meshio <https://github.com/nschloe/meshio>`__ in Python.

Collision Mesh
--------------

First, we need to create a collision mesh. The ``CollisionMesh`` data structure represents the surface geometry used for collision processing.

We will start by creating a collision mesh from a ``bunny.ply`` mesh file (you can find the mesh `here <https://github.com/ipc-sim/ipc-toolkit-tests-data/blob/main/bunny.ply>`__):

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            #include <ipc/ipc.hpp>

            #include <Eigen/Core>
            #include <Eigen/Sparse>
            #include <igl/read_triangle_mesh.h>
            #include <igl/edges.h>

            // ...

            Eigen::MatrixXd rest_positions;
            Eigen::MatrixXi edges, faces;
            igl::read_triangle_mesh("bunny.ply", rest_positions, faces);
            igl::edges(faces, edges);

            ipc::CollisionMesh collision_mesh(rest_positions, edges, faces);

    .. md-tab-item:: Python

        .. code-block:: python

            import ipctk

            import meshio

            mesh = meshio.read("bunny.ply")
            rest_positions = mesh.points
            faces = mesh.cells_dict["triangle"]
            edges = ipctk.edges(faces)

            collision_mesh = ipctk.CollisionMesh(rest_positions, edges, faces)

The matrix ``rest_positions`` contains the undeformed positions of the vertices. It should be :math:`|V| \times d` where :math:`|V|` is the number of vertices and :math:`d \in \{2, 3\}` is the dimension.
Each row of the ``edges`` and ``faces`` matrices contains the vertex IDs (row number in ``rest_positions``) of the edge or face's vertices.
The sizes of ``edges`` and ``faces`` are ``#E x 2`` and ``#F x 3`` respectively (``#E`` and ``#F`` are the number of edges and faces).

.. note::
   Only linear triangular faces are supported. If your mesh has nonlinear or non-triangular faces, you will need to triangulate them.

.. note::
   In 2D only the ``edges`` matrix is required. In 3D both ``edges`` and ``faces`` are required.

Collisions
----------

Now that we have a collision mesh, we can compute the collision barrier potential. To do this we first need to build the set of active collisions (``NormalCollisions``).

To start we need the current positions of the ``vertices``. For this tutorial, we squash the bunny to 1% of its original height.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            Eigen::MatrixXd vertices = collision_mesh.rest_positions();
            vertices.col(1) *= 0.01; // Squash the bunny in the y-direction

    .. md-tab-item:: Python

        .. code-block:: python

            vertices = collision_mesh.rest_positions.copy()
            vertices[:, 1] *= 0.01  # Squash the bunny in the y-direction

Using these deformed positions, we can build the set of active collisions.
For this, we need to specify :math:`\hat{d}` (``dhat``), the IPC barrier activation distance.
We will use a value of :math:`\hat{d} = 10^{-3}`.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            const double dhat = 1e-3;

            ipc::NormalCollisions collisions;
            collisions.build(collision_mesh, vertices, dhat);

    .. md-tab-item:: Python

        .. code-block:: python

            dhat = 1e-3

            collisions = ipctk.NormalCollisions()
            collisions.build(collision_mesh, vertices, dhat)

This will automatically use a spatial data structure to perform a broad-phase culling and then perform a narrow-phase culling by computing distances (discarding any collision candidates with a distance :math:`> \hat{d}`).

Barrier Potential
^^^^^^^^^^^^^^^^^

Now we can compute the barrier potential using the ``BarrierPotential`` class.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            const double stiffness = 1e3; // barrier stiffness (kappa)
            const ipc::BarrierPotential B(dhat, stiffness);
            double barrier_potential = B(collisions, collision_mesh, vertices);

    .. md-tab-item:: Python

        .. code-block:: python

            stiffness = 1e3  # barrier stiffness (kappa)
            B = ipctk.BarrierPotential(dhat, stiffness)
            barrier_potential = B(collisions, collision_mesh, vertices)

Here ``stiffness`` (:math:`\kappa`) is the barrier stiffness (a weight that is multiplied by the barrier potential to better scale it relative to the energy potential).
This returns a scalar value ``barrier_potential`` which is the sum of the barrier potentials for each active collision.

Mathematically this is defined as

.. math::
   B(\mathbf{x}) = \sum_{k \in C} \kappa b(d_k(\mathbf{x}); \hat{d}),

where :math:`\mathbf{x}` is our deformed vertex positions, :math:`C` is the active collisions, :math:`d_k` is the distance (squared) of the :math:`k`-th active collision, and :math:`b` is IPC's C2-clamped log-barrier function.

Barrier Potential Derivatives
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

We can also compute the first and second derivatives of the barrier potential with respect to the vertex positions.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            Eigen::VectorXd barrier_potential_grad =
                B.gradient(collisions, collision_mesh, vertices);

            Eigen::SparseMatrix<double> barrier_potential_hess =
                B.hessian(collisions, collision_mesh, vertices);

    .. md-tab-item:: Python

        .. code-block:: python

            barrier_potential_grad = B.gradient(collisions, collision_mesh, vertices)

            barrier_potential_hess = B.hessian(collisions, collision_mesh, vertices)

These return the gradient and Hessian of the barrier potential as a dense vector and sparse matrix, respectively.

The derivatives are taken with respect to the row-wise flattened vertices. That is, for ``vertices``

.. math::
    \begin{bmatrix}
    x_1 & y_1 & z_1 \\
    & \vdots & \\
    x_n & y_n & z_n \\
    \end{bmatrix},

you will get the gradient of size :math:`|V|d \times 1` with the order

.. math::
    \nabla B = \begin{bmatrix}
    \frac{\partial B}{\partial x_1} &
    \frac{\partial B}{\partial y_1} &
    \frac{\partial B}{\partial z_1} &
    \cdots &
    \frac{\partial B}{\partial x_n} &
    \frac{\partial B}{\partial y_n} &
    \frac{\partial B}{\partial z_n}
    \end{bmatrix}^\top,

and the Hessian of size :math:`|V|d \times |V|d` with the order

.. math::
    \nabla^2 B = \begin{bmatrix}
    \frac{\partial^2 B}{\partial x_1^2} &
    \frac{\partial^2 B}{\partial x_1 \partial y_1} &
    \frac{\partial^2 B}{\partial x_1 \partial z_1} &
    \cdots &
    \frac{\partial^2 B}{\partial x_1 \partial x_n} &
    \frac{\partial^2 B}{\partial x_1 \partial y_n} &
    \frac{\partial^2 B}{\partial x_1 \partial z_n} \\
    %
    \frac{\partial^2 B}{\partial y_1 \partial x_1} &
    \frac{\partial^2 B}{\partial y_1^2} &
    \frac{\partial^2 B}{\partial y_1 \partial z_1} &
    \cdots &
    \frac{\partial^2 B}{\partial y_1 \partial x_n} &
    \frac{\partial^2 B}{\partial y_1 \partial y_n} &
    \frac{\partial^2 B}{\partial y_1 \partial z_n} \\
    %
    \frac{\partial^2 B}{\partial z_1 \partial x_1} &
    \frac{\partial^2 B}{\partial z_1 \partial y_1} &
    \frac{\partial^2 B}{\partial z_1^2} &
    \cdots &
    \frac{\partial^2 B}{\partial z_1 \partial x_n} &
    \frac{\partial^2 B}{\partial z_1 \partial y_n} &
    \frac{\partial^2 B}{\partial z_1 \partial z_n} \\
    %
    \vdots & \vdots & \vdots & \ddots & \vdots & \vdots & \vdots \\
    %
    \frac{\partial^2 B}{\partial x_n \partial x_1} &
    \frac{\partial^2 B}{\partial x_n \partial y_1} &
    \frac{\partial^2 B}{\partial x_n \partial z_1} &
    \cdots &
    \frac{\partial^2 B}{\partial x_n^2} &
    \frac{\partial^2 B}{\partial x_n \partial y_n} &
    \frac{\partial^2 B}{\partial x_n \partial z_n} \\
    %
    \frac{\partial^2 B}{\partial y_n \partial x_1} &
    \frac{\partial^2 B}{\partial y_n \partial y_1} &
    \frac{\partial^2 B}{\partial y_n \partial z_1} &
    \cdots &
    \frac{\partial^2 B}{\partial y_n \partial x_n} &
    \frac{\partial^2 B}{\partial y_n^2} &
    \frac{\partial^2 B}{\partial y_n \partial z_n} \\
    %
    \frac{\partial^2 B}{\partial z_n \partial x_1} &
    \frac{\partial^2 B}{\partial z_n \partial y_1} &
    \frac{\partial^2 B}{\partial z_n \partial z_1} &
    \cdots
    &
    \frac{\partial^2 B}{\partial z_n \partial x_n} &
    \frac{\partial^2 B}{\partial z_n \partial y_n} &
    \frac{\partial^2 B}{\partial z_n^2}
    \end{bmatrix}.

.. note::

    This row-major derivative ordering is the default. If your simulation framework uses a column-major DOF layout, the IPC Toolkit can be configured to use that instead. See :ref:`Vertex Derivative Layout <vertex-derivative-layout>` for details.

Adaptive Barrier Stiffness
^^^^^^^^^^^^^^^^^^^^^^^^^^

The last piece of the barrier potential is the barrier stiffness. This is a weight that is multiplied by the barrier potential to better scale it relative to the energy potential. This can be a fixed value or adaptive.

To compute the adaptive barrier stiffness, we can use two functions: ``initial_barrier_stiffness`` and ``update_barrier_stiffness``. The function ``initial_barrier_stiffness`` computes the initial value from the current energy and barrier potential gradients. This function also provides a minimum and maximum value for the barrier stiffness. The function ``update_barrier_stiffness`` updates the barrier stiffness if the minimum distance has become too small.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            // (beginning of nonlinear solve)

            Eigen::VectorXd grad_energy = ...; // gradient of elastic energy potential
            double avg_mass = ...; // average mass of the mesh vertices
            Eigen::VectorXd grad_barrier = B.gradient(collisions, collision_mesh, vertices);

            double bbox_diagonal = ipc::world_bbox_diagonal_length(vertices);

            double max_barrier_stiffness; // output of initial_barrier_stiffness
            double barrier_stiffness = ipc::initial_barrier_stiffness(
                bbox_diagonal, B.barrier(), dhat, avg_mass, grad_energy,
                grad_barrier, max_barrier_stiffness);

            double prev_distance = collisions.compute_minimum_distance(
                collision_mesh, vertices);

            // ...

            // (end of nonlinear iteration)

            double curr_distance =
                collisions.compute_minimum_distance(collision_mesh, vertices);

            barrier_stiffness = ipc::update_barrier_stiffness(
                prev_distance, curr_distance, max_barrier_stiffness, barrier_stiffness,
                bbox_diagonal);

            prev_distance = curr_distance;

            // (next iteration)

    .. md-tab-item:: Python

        .. code-block:: python

            # (beginning of nonlinear solve)

            grad_energy = ...  # gradient of elastic energy potential
            avg_mass = ...  # average mass of the mesh vertices
            grad_barrier = B.gradient(collisions, collision_mesh, vertices)

            bbox_diagonal = ipctk.world_bbox_diagonal_length(vertices)

            barrier_stiffness, max_barrier_stiffness = ipctk.initial_barrier_stiffness(
                bbox_diagonal, B.barrier, dhat, avg_mass, grad_energy, grad_barrier)

            prev_distance = collisions.compute_minimum_distance(collision_mesh, vertices)

            # ...

            # (end of nonlinear iteration)

            curr_distance = collisions.compute_minimum_distance(collision_mesh, vertices)

            barrier_stiffness = ipctk.update_barrier_stiffness(
                prev_distance, curr_distance, max_barrier_stiffness, barrier_stiffness,
                bbox_diagonal)

            prev_distance = curr_distance

            # (next iteration)

.. _modeling-thickness:

Modeling Thickness
^^^^^^^^^^^^^^^^^^

We implement the thickness model of :cite:t:`Li2021CIPC` to apply an offset (referred to as :math:`\xi` in :cite:p:`Li2021CIPC` or :math:`d_\min` here) to the collisions. This is useful for modeling the thickness of a shell or cloth.

To add a collision offset, we need to set the ``dmin`` variable. For example, we can set the collision offset :math:`d_\min=10^{-3}` and :math:`\hat{d}=10^{-4}`:

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            const double dhat = 1e-4;
            const double dmin = 1e-3;

            ipc::NormalCollisions collisions;
            collisions.build(collision_mesh, vertices, dhat, dmin);

    .. md-tab-item:: Python

        .. code-block:: python

            dhat = 1e-4
            dmin = 1e-3

            collisions = ipctk.NormalCollisions()
            collisions.build(collision_mesh, vertices, dhat, dmin)

This will then set the ``dmin`` field in all of the ``NormalCollision`` objects stored in the ``collisions``.

.. note::
    Currently, only a single thickness value is supported for the entire mesh.

It is also important to use the same :math:`d_\min` when performing CCD (see :ref:`Minimum Separation CCD <minimum-separation-ccd>`).

Friction
--------

Computing the friction dissipative potential is similar to the barrier potential, but because it is a lagged model, we need to build it from a fixed set of collisions.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            ipc::TangentialCollisions tangential_collisions;
            tangential_collisions.build(
                collision_mesh, vertices, collisions, B, mu);

    .. md-tab-item:: Python

        .. code-block:: python

            tangential_collisions = ipctk.TangentialCollisions()
            tangential_collisions.build(
                collision_mesh, vertices, collisions, B, mu)

Here ``mu`` (:math:`\mu`) is the (global) coefficient of friction.

.. note::
   The barrier stiffness (:math:`\kappa`) is retrieved from the normal potential ``B`` and used to compute the lagged normal force magnitudes.

Friction Dissipative Potential
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Now we can compute the friction dissipative potential using the ``FrictionPotential`` class.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            const ipc::FrictionPotential D(eps_v);
            double friction_potential = D(tangential_collisions, collision_mesh, velocity);

    .. md-tab-item:: Python

        .. code-block:: python

            D = ipctk.FrictionPotential(eps_v)
            friction_potential = D(tangential_collisions, collision_mesh, velocity)

Here ``eps_v`` (:math:`\epsilon_v`) is the static friction threshold (in units of velocity) used to smoothly transition from dynamic to static friction.

.. important::
   In :cite:t:`Li2020IPC`, friction was based on displacement :math:`\mathbf{u}=\mathbf{x}-\mathbf{x}^t`, but this limits the time-integration scheme for friction to  implicit Euler.

   Here, the friction potential is a function of the velocities rather than the positions. We can compute the velocities directly from the current and previous position(s) based on our time-integration scheme. For example, if we are using backward Euler integration, then the velocity is

   .. math::
      \mathbf{v} = \frac{\mathbf{x} - \mathbf{x}^t}{h},

   where :math:`\mathbf{x}` is the current position, :math:`\mathbf{x}^t` is the previous position, and :math:`h` is the time step size.

   Additionally, the parameter :math:`\epsilon_v h` in :cite:t:`Li2020IPC` is now simply :math:`\epsilon_v`.

This returns a scalar value ``friction_potential`` which is the sum of the individual friction potentials.

Mathematically this is defined as

.. math::
   D(\mathbf{v}) = \sum_{k \in C} \mu\lambda_k^nf_0\left(\|\mathbf{T}_k^\top \mathbf{v}\|; \epsilon_v\right),

where :math:`C` is the lagged collisions, :math:`\lambda_k^n` is the normal force magnitude for the :math:`k`-th collision, :math:`\mathbf{T}_k` is the tangential basis for the :math:`k`-th collision, and :math:`f_0` is the smooth friction function used to approximate the non-smooth transition from dynamic to static friction.

Derivatives
^^^^^^^^^^^

We can also compute the first and second derivatives of the friction dissipative potential with respect to the velocities.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            Eigen::VectorXd friction_potential_grad =
                D.gradient(tangential_collisions, collision_mesh, velocity);

            Eigen::SparseMatrix<double> friction_potential_hess =
                D.hessian(tangential_collisions, collision_mesh, velocity);

    .. md-tab-item:: Python

        .. code-block:: python

            friction_potential_grad = D.gradient(
                tangential_collisions, collision_mesh, velocity)

            friction_potential_hess = D.hessian(
                tangential_collisions, collision_mesh, velocity)

.. important::

    When computing the derivatives with respect to positions, the chain rule is applied to :math:`\mathbf{v}(\mathbf{x})`. However, this does not produce the correct friction force. To correct this, we need to divide :math:`D` by :math:`\partial \mathbf{v}/\partial \mathbf{x}`. This will cancel out the chain rule to get the correct friction force.

    This assumes that :math:`\partial \mathbf{v}/\partial \mathbf{x}` is a constant (i.e., :math:`\mathbf{v}(\mathbf{x})` is a linear function). This assumption is valid for many popular time integration schemes (e.g., Implicit Euler, Implicit Newmark, and BDF).

    Note, you still apply the chain rule to the hessian -- i.e., multiply :math:`\nabla^2 D` by :math:`\partial \mathbf{v}/\partial \mathbf{x}`.

Continuous Collision Detection
------------------------------

The last high-level component of the IPC Toolkit library is continuous collision detection (CCD). This is a method for determining if and at what time two objects will collide. This can be incorporated in a simulation nonlinear solver's line search to determine the maximum step size allowable before a collision occurs.

There are two main functions for doing this: ``is_step_collision_free`` and ``compute_collision_free_stepsize``. The former returns a boolean value indicating if the step is collision-free, and the latter returns the maximum step size that is collision-free. Both functions take the same arguments, but ``compute_collision_free_stepsize`` is the more convenient function to use as it returns the maximum step size.

The following example determines the maximum step size allowable between the rest_positions and the squashed bunny.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            Eigen::MatrixXd vertices_t0 = collision_mesh.rest_positions(); // vertices at t=0
            Eigen::MatrixXd vertices_t1 = vertices_t0;                     // vertices at t=1
            vertices_t1.col(1) *= 0.01; // squash the mesh in the y-direction

            double max_step_size = ipc::compute_collision_free_stepsize(
                    collision_mesh, vertices_t0, vertices_t1);

            Eigen::MatrixXd collision_free_vertices =
                (vertices_t1 - vertices_t0) * max_step_size + vertices_t0;
            assert(ipc::is_step_collision_free(
                collision_mesh, vertices_t0, collision_free_vertices));

    .. md-tab-item:: Python

        .. code-block:: python

            vertices_t0 = collision_mesh.rest_positions # vertices at t=0
            vertices_t1 = vertices_t0.copy()            # vertices at t=1
            vertices_t1[:, 1] *= 0.01 # squash the mesh in the y-direction

            max_step_size = ipctk.compute_collision_free_stepsize(
                    collision_mesh, vertices_t0, vertices_t1)

            collision_free_vertices = (
                (vertices_t1 - vertices_t0) * max_step_size + vertices_t0)
            assert ipctk.is_step_collision_free(
                collision_mesh, vertices_t0, collision_free_vertices)

CCD is comprised of two parts (phases): broad-phase and narrow-phase.

Broad-Phase
^^^^^^^^^^^

The broad phase takes all possible pairings (quadratic in size) and eliminates (culls) pairs whose bounding boxes do not overlap. This is done using a spatial data structure (e.g., a hash grid or spatial hash).

The ``Candidates`` class represents the culled set of candidate pairs and is built by using a broad-phase method. The following example shows how to use the broad phase to determine the candidate pairs between the rest_positions and the squashed bunny.

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            #include <ipc/candidates/candidates.hpp>

            ipc::Candidates candidates;
            ipc::LBVH broad_phase;
            candidates.build(
                collision_mesh, vertices_t0, vertices_t1,
                /*inflation_radius=*/0.0, &broad_phase);

    .. md-tab-item:: Python

        .. code-block:: python

            candidates = ipctk.Candidates()
            candidates.build(
                collision_mesh, vertices_t0, vertices_t1,
                broad_phase=ipctk.LBVH())

Possible values for ``broad_phase`` are: ``BruteForce`` (parallel brute force culling), ``HashGrid``, ``SpatialHash`` (implementation from the original IPC codebase), ``LBVH`` (CPU implementation of :cite:t:`Karras2012HPG` using TBB), ``SweepAndPrune`` (a.k.a. Sort-and-Sweep from :cite:t:`Baraff1992PhD`; requires ``IPC_TOOLKIT_WITH_SCALABLE_CCD``, on by default), ``SweepAndTiniestQueue`` (method of :cite:t:`Belgrod2023Time`; requires CUDA and ``IPC_TOOLKIT_WITH_SCALABLE_CCD``), or ``cuda.LBVH`` (``ipc::cuda::LBVH`` in C++; the GPU counterpart of ``LBVH``, building and traversing the same hierarchy on the device; requires CUDA). The default is ``LBVH``.

Narrow-Phase
^^^^^^^^^^^^

The narrow phase computes the time of impact between two primitives (e.g., a point and a triangle or two edges in 3D). Narrow-phase algorithms are implemented as subclasses of ``NarrowPhaseCCD``. The default is ``TightInclusionCCD``, the Tight Inclusion CCD method of :cite:t:`Wang2021TightInclusion`, as it is provably conservative (i.e., never misses collisions), accurate (i.e., rarely reports false positives), and efficient. It is what every function taking a ``narrow_phase_ccd`` argument uses unless you pass something else.

Two other implementations are also available:

- ``AdditiveCCD``, the method of :cite:t:`Li2021CIPC`, is much faster than Tight Inclusion (>100×) and reliable in practice. It does not account for rounding error in its distance computations, so in theory it can miss collisions, but its default margin (10% of the initial separation) is large enough to avoid this. The cost of that margin is a less accurate time of impact and more false positives. Shrinking it -- pushing ``conservative_rescaling`` toward ``1.0`` -- tightens the time of impact but is what can introduce false negatives. Tight Inclusion accounts for the rounding error, so it can reduce its tolerance without that trade-off :cite:p:`Belgrod2023Time`.
- ``InexactCCD``, the original method from the IPC codebase, is disabled by default. To use it, set the ``IPC_TOOLKIT_WITH_INEXACT_CCD`` CMake option to ``ON``.

All three use the same expression for their conservative margin, stopping short of contact at a separation of

.. math::
   d_\min + (1 - r)(d_0 - d_\min),

where :math:`r` is ``conservative_rescaling`` and :math:`d_0` is the distance at :math:`t=0`. Note that the margin is a fraction of the initial separation *in excess of* :math:`d_\min`, not of the raw distance. ``TightInclusionCCD`` differs only in additionally capping the second term at :math:`10^{-4}` (see the note below), which is why it usually reports a time of impact much closer to the exact one than ``AdditiveCCD`` does for the same query.

The following example shows how to use the narrow phase to determine if a point is colliding with a triangle (static in this case).

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            #include <ipc/ccd/tight_inclusion_ccd.hpp>

            // ...

            Eigen::Vector3d p_t0(0.0, -1.0, 0.0); // point at t=0
            Eigen::Vector3d p_t1(0.0,  1.0, 0.0); // point at t=1

            Eigen::Vector3d t0_t0(-1.0, 0.0,  1.0); // triangle vertex 0 at t=0
            Eigen::Vector3d t1_t0( 1.0, 0.0,  1.0); // triangle vertex 1 at t=0
            Eigen::Vector3d t2_t0( 0.0, 0.0, -1.0); // triangle vertex 2 at t=0

            // static triangle
            Eigen::Vector3d t0_t1 = t0_t0; // triangle vertex 0 at t=1
            Eigen::Vector3d t1_t1 = t1_t0; // triangle vertex 1 at t=1
            Eigen::Vector3d t2_t1 = t2_t0; // triangle vertex 2 at t=1

            double toi; // output time of impact
            bool is_colliding = ipc::TightInclusionCCD().point_triangle_ccd(
                p_t0, t0_t0, t1_t0, t2_t0, p_t1, t0_t1, t1_t1, t2_t1, toi);
            assert(is_colliding);
            assert(toi <= 0.5); // conservative estimate of the exact TOI of 0.5

    .. md-tab-item:: Python

        .. code-block:: python

            import numpy as np
            import ipctk

            p_t0 = np.array([0.0, -1.0, 0.0]) # point at t=0
            p_t1 = np.array([0.0,  1.0, 0.0]) # point at t=1

            t0_t0 = np.array([-1.0, 0.0,  1.0]) # triangle vertex 0 at t=0
            t1_t0 = np.array([ 1.0, 0.0,  1.0]) # triangle vertex 1 at t=0
            t2_t0 = np.array([ 0.0, 0.0, -1.0]) # triangle vertex 2 at t=0

            # static triangle
            t0_t1 = t0_t0 # triangle vertex 0 at t=1
            t1_t1 = t1_t0 # triangle vertex 1 at t=1
            t2_t1 = t2_t0 # triangle vertex 2 at t=1

            # returns a boolean indicating if the point is colliding with the triangle
            # and the time of impact (TOI)
            is_colliding, toi = ipctk.TightInclusionCCD().point_triangle_ccd(
                p_t0, t0_t0, t1_t0, t2_t0, p_t1, t0_t1, t1_t1, t2_t1)
            assert is_colliding
            assert toi <= 0.5 # conservative estimate of the exact TOI of 0.5

.. note::
   The returned time of impact is a *conservative* under-estimate, so do not test
   it for exact equality. For the query above the exact TOI is ``0.5``, but the
   returned value is slightly less than that.

   ``TightInclusionCCD`` achieves this primarily by inflating the *distance* at
   which the query stops rather than by scaling the resulting TOI. It runs the
   narrow-phase query with a minimum separation of

   .. math::
      d_\min + \min\left((1 - r)(d_0 - d_\min),\ 10^{-4}\right),

   where :math:`r` is ``conservative_rescaling`` and :math:`d_0` is the distance
   at :math:`t=0`. The TOI therefore comes back early by roughly that separation
   divided by the distance travelled. Note the :math:`10^{-4}` cap: for
   well-separated primitives it is what binds, so changing
   ``conservative_rescaling`` has no effect on the result.

   The TOI itself is multiplied by ``conservative_rescaling`` only in a fallback
   path, when the query above returns a TOI below
   ``TightInclusionCCD::SMALL_TOI``; the query is then rerun with the true
   :math:`d_\min` and the result scaled to keep it away from zero.

Alternatively, the ``FaceVertexCandidate`` class contains a ``ccd`` function that can be used to determine if the face-vertex pairing is colliding. It takes the *stencil* vertices (the four vertices of the face-vertex pair), which you can gather from the full vertex matrix using ``CollisionStencil::dof``:

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            ipc::FaceVertexCandidate candidate = ...; // face-vertex candidate

            const Eigen::MatrixXi& edges = collision_mesh.edges();
            const Eigen::MatrixXi& faces = collision_mesh.faces();

            double toi; // output time of impact
            bool is_colliding = candidate.ccd(
                candidate.dof(vertices_t0, edges, faces),
                candidate.dof(vertices_t1, edges, faces), toi);

    .. md-tab-item:: Python

        .. code-block:: python

            candidate = ... # face-vertex candidate

            edges, faces = collision_mesh.edges, collision_mesh.faces

            # returns a boolean indicating if the point is colliding with the triangle
            # and the time of impact (TOI)
            is_colliding, toi = candidate.ccd(
                candidate.dof(vertices_t0, edges, faces),
                candidate.dof(vertices_t1, edges, faces))

The same can be done for point-edge collisions using the ``NarrowPhaseCCD::point_edge_ccd`` method or ``EdgeVertexCandidate`` class and for edge-edge collisions using the ``NarrowPhaseCCD::edge_edge_ccd`` method or ``EdgeEdgeCandidate`` class.

.. _minimum-separation-ccd:

Minimum Separation
^^^^^^^^^^^^^^^^^^

We can also perform CCD with a minimum separation distance. This is useful when modeling thickness (see, e.g., :ref:`Modeling Thickness <modeling-thickness>`).

To do this, we need to set the ``min_distance`` parameter when calling ``is_step_collision_free`` and ``compute_collision_free_stepsize``. For example, we can set the minimum separation distance to :math:`d_\min=10^{-4}`:

.. md-tab-set::

    .. md-tab-item:: C++

        .. code-block:: c++

            double max_step_size = ipc::compute_collision_free_stepsize(
                    collision_mesh, vertices_t0, vertices_t1, /*min_distance=*/1e-4);

            Eigen::MatrixXd collision_free_vertices =
                (vertices_t1 - vertices_t0) * max_step_size + vertices_t0;
            assert(ipc::is_step_collision_free(
                collision_mesh, vertices_t0, collision_free_vertices,
                /*min_distance=*/1e-4));

    .. md-tab-item:: Python

        .. code-block:: python

            max_step_size = ipctk.compute_collision_free_stepsize(
                    collision_mesh, vertices_t0, vertices_t1, min_distance=1e-4)

            collision_free_vertices = (
                (vertices_t1 - vertices_t0) * max_step_size + vertices_t0)
            assert ipctk.is_step_collision_free(
                collision_mesh, vertices_t0, collision_free_vertices,
                min_distance=1e-4)
