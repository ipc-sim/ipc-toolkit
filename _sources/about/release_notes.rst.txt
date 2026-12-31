Release Notes
=============

.. role:: cpp(code)
   :language: c++
.. role:: cmake(code)
   :language: cmake

v2.0.0 (alpha)
--------------

.. warning::
   This is an in-development alpha release. The API is not yet stable.

Highlights
~~~~~~~~~~

- Add rigid and affine body dynamics as library components, glTF scene I/O, and a demo simulator that assembles them. See :doc:`../tutorials/rigid_affine_dynamics` (`#184 <https://github.com/ipc-sim/ipc-toolkit/pull/184>`_).
- Contact Hessian assembly is now block-accelerated. Local per-collision Hessians scatter straight into MeshFEMSparse :cite:p:`Mohammadian2026MeshFEM` block-CSC storage, and the full-mesh DOF map is folded into that scatter instead of being applied afterwards. Callers do not have to change anything to benefit: on Puffer-Ball (512k collisions) assembling a Hessian goes from 918 ms to 46 ms (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_).
- Templated distance, barrier, normal, tangent-basis, closest-point, relative-velocity, and area functions on the scalar type and dimension. This adds ``float`` support alongside ``double`` (and autodiff scalars where already supported). This is 1.5–4.8× faster for select functons; see Performance below (`#249 <https://github.com/ipc-sim/ipc-toolkit/pull/249>`_).
- Update Tight Inclusion to ``1.1.0``, which adds a bucket depth-first-search root finder and makes it the default (`#248 <https://github.com/ipc-sim/ipc-toolkit/pull/248>`_).
- Update the tutorials to match the current API, and fill the gaps in the Python bindings they depend on (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_).

New Features |:rocket:|
~~~~~~~~~~~~~~~~~~~~~~~

- Add rigid and affine body dynamics (`#184 <https://github.com/ipc-sim/ipc-toolkit/pull/184>`_).

  - :cpp:class:`ipc::rigid::RigidBodies` is a :cpp:class:`ipc::CollisionMesh` of all bodies, so the contact, friction, and adhesion potentials work on it unchanged. :cpp:class:`ipc::rigid::RigidCandidates` follows the curved rigid trajectories for CCD.
  - The body terms are written once in affine coordinates: inertia, body forces, orthogonality, an augmented Lagrangian for kinematic bodies, and joints (:cpp:class:`ipc::affine::JointConstraints`).
  - :cpp:class:`ipc::dynamics::BodyPotentials` sums them for either model, and :cpp:class:`ipc::dynamics::BDF` provides time integration.

- Add glTF scene reading and animation writing with :cpp:func:`ipc::rigid::read_gltf` and :cpp:func:`ipc::rigid::write_gltf`. Requires ``IPC_TOOLKIT_WITH_GLTF``, which defaults to the value of ``IPC_TOOLKIT_BUILD_DEMO`` (`#184 <https://github.com/ipc-sim/ipc-toolkit/pull/184>`_).
- Add a demo simulator in ``demo/``, exposed in Python as ``ipctk.demo``. It is controlled by ``IPC_TOOLKIT_BUILD_DEMO``, which is off by default and fetches PolySolve (`#184 <https://github.com/ipc-sim/ipc-toolkit/pull/184>`_).
- Expose the intersection coordinates of an edge–triangle intersection through a new :cpp:func:`ipc::edge_triangle_intersection` overload, which reports the barycentric coordinates :math:`(u, v)` on the triangle and the parameter :math:`t` along the edge (`#245 <https://github.com/ipc-sim/ipc-toolkit/pull/245>`_).
- Add :cpp:func:`ipc::CollisionMesh::face_normals`, computing the unit normal of each face for a given set of vertex positions (3D only) (`#245 <https://github.com/ipc-sim/ipc-toolkit/pull/245>`_).
- Add :cpp:func:`ipc::project_to_psd_in_place` and :cpp:func:`ipc::is_positive_definite`, both callable from CUDA device code for fixed-size matrices. :cpp:func:`ipc::project_to_psd` now runs through them, so a positive definite matrix skips the eigensolve.
- Add :cpp:class:`ipc::cuda::LBVH`, a GPU broad phase that builds the vertex/edge/face AABBs and BVHs and runs the traversal and shared-vertex filtering on the device, producing the same candidates as :cpp:class:`ipc::LBVH` for any vertex filter (`#260 <https://github.com/ipc-sim/ipc-toolkit/pull/260>`_). Requires ``IPC_TOOLKIT_WITH_CUDA``; selectable through ``BroadPhaseMethod::LBVH_CUDA``.

  - The Apetrei :cite:p:`Apetrei2014FastAS` bottom-up build, the BVH descent, and the shared-vertex exclusion are one ``ipc::details`` implementation shared by the CPU and CUDA broad phases; each platform supplies only its parallel launch, its sort, and its atomics.
  - ``detect_*_candidates_device()`` return a view of the candidate pairs left on the device for a GPU-native pipeline.

- Add two-tree queries to :cpp:class:`ipc::cuda::LBVH`: another LBVH's leaves descend its BVHs, for every pair of primitive types, as :cpp:class:`ipc::LBVH`'s queries against ``LBVH::Leaves`` do (`#321 <https://github.com/ipc-sim/ipc-toolkit/pull/321>`_). ``VertexOffsets`` places both LBVHs' vertices in the numbering the vertex filter sees. :cpp:class:`ipc::LBVH` gains the edge-face, face-edge, and face-face queries against ``Leaves``.
- Run additive CCD in CUDA device code: ``ipc::additive_point_point_ccd``, ``additive_point_edge_ccd``, ``additive_point_triangle_ccd``, and ``additive_edge_edge_ccd`` are host/device templates instantiated for ``float`` and ``double``, and :cpp:class:`ipc::AdditiveCCD` calls them, so the host and device share one implementation (`#324 <https://github.com/ipc-sim/ipc-toolkit/pull/324>`_).

  - An optional ``Compute`` template parameter runs a query in a narrower precision. The points are shifted by their mean before the cast, so positions far from the origin keep the bits that matter near contact.

- Add ``ipc::cuda::compute_collision_free_stepsize``, which pairs :cpp:class:`ipc::cuda::LBVH` with device additive CCD so the candidates never leave the GPU (`#324 <https://github.com/ipc-sim/ipc-toolkit/pull/324>`_). :cpp:func:`ipc::compute_collision_free_stepsize` uses it for a ``cuda::LBVH`` with :cpp:class:`ipc::AdditiveCCD`. Requires ``IPC_TOOLKIT_WITH_CUDA``.

  - Every query stops at the running earliest time of impact. Queries that reach an iteration cap, or edge pairs ``float`` would misjudge as parallel, are rerun on the CPU in ``double``.
  - It runs in ``double`` by default and matches the CPU's result; ``AdditiveCCDStepsizeOptions`` selects ``float``.
  - Meshes the device pipeline doesn't handle (2D, codimensional vertices, per-primitive thickness, or a collision filter the LBVH can't apply on the device) run the CPU pipeline with the same broad phase.

API Changes |:wrench:|
~~~~~~~~~~~~~~~~~~~~~~

- ``BroadPhase::detect_*_candidates()`` now uniformly **clear** their output vector first on every broad phase, so it holds exactly that detection's result (`#260 <https://github.com/ipc-sim/ipc-toolkit/pull/260>`_). Previously half the implementations overwrote and half appended; all in-library callers pass an empty vector, so their results are unchanged.
- Add :cpp:func:`ipc::CollisionFilter::accepts_all`, true for a filter that holds no predicate (the default), so a broad phase can skip per-pair filtering entirely (`#260 <https://github.com/ipc-sim/ipc-toolkit/pull/260>`_). Composing with an accept-all filter now short-circuits: ``f | accept_all`` is accept-all and ``f & accept_all`` is ``f``.
- Add ``BroadPhaseMethod::NUM_BROAD_PHASE_METHODS`` as a sentinel for the number of methods (`#260 <https://github.com/ipc-sim/ipc-toolkit/pull/260>`_).
- Add ``CollisionFilter::terms()``: the built-in filters, and intersections of them, keep what they test as data, so :cpp:class:`ipc::cuda::LBVH` applies them on the device instead of filtering every candidate on the host (`#321 <https://github.com/ipc-sim/ipc-toolkit/pull/321>`_). Copying a patches or connected-components filter no longer copies its labels.
- Add :cpp:func:`ipc::BroadPhase::build` overloads that take a per-vertex inflation on top of the inflation radius (`#320 <https://github.com/ipc-sim/ipc-toolkit/pull/320>`_). ``Candidates::build`` passes per-vertex thickness through them, so :cpp:class:`ipc::cuda::LBVH` now builds thickness-inflated boxes on the device; every other broad phase gives the same candidates as before.
- :cpp:func:`ipc::project_to_psd` and :cpp:func:`ipc::project_to_pd` take any dense Eigen expression (``const Eigen::MatrixBase<Derived>&``) and return its ``PlainObject``. Calls that let the arguments deduce are unchanged; code that named the six ``Eigen::Matrix`` template arguments explicitly, such as taking the function's address, must name ``Derived`` instead. They also work in ``float`` now.
- Update Tight Inclusion from ``1.0.6`` to ``1.1.0`` (`#248 <https://github.com/ipc-sim/ipc-toolkit/pull/248>`_).

  - Adds a ``BUCKET_DEPTH_FIRST_SEARCH`` root-finding method, which upstream makes the default for ``edgeEdgeCCD`` and ``vertexFaceCCD``.
  - The method is exposed in the Python ``CCDRootFindingMethod`` enum, and ``ipctk.tight_inclusion.edge_edge_ccd`` and ``point_triangle_ccd`` now default to it so the bindings match the C++ default.

- ``Potential::gradient`` and ``Potential::hessian`` take a new ``in_full_dof`` flag, folding the full-mesh DOF map into assembly (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_). Non-selection DOF maps fall back internally, so the flag is always safe to pass.
- Add a ``HessianAssembler`` interface separating local derivative evaluation from global matrix construction (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_).

  - The previous triplet path lives on unchanged as ``TripletHessianAssembler`` and remains the fallback when the option is off.
  - Hold a ``MeshFEMHessianAssembler`` across ``Potential::hessian`` calls to get sparsity-pattern reuse, or call ``block_matrix()`` for the native block-CSC matrix if your solver can consume it.

- Move gradient assembly into a shared ``ipc::assemble_gradient`` (``ipc/utils/gradient_assembler.hpp``) that all five gradient-producing potentials route through (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_).

- Templatize the distance, tangent, friction, adhesion, and geometry functions on the scalar type.

  - Functions now take a scalar template parameter ``T`` and are instantiated for ``float``, ``double``, ``xsimd::batch<float>``, and ``xsimd::batch<double>`` types.
  - 💥 **[Breaking]** Mixed-precision calls no longer deduce: ``barrier(float_d, 0.001)`` must become ``barrier(float_d, 0.001f)``.
  - 💥 **[Breaking]** The gradients/Hessians of the point-point, point-line, and point-edge distances and the ``normalization_*`` functions now return **fixed-size** Eigen types (e.g. ``Eigen::Vector<T, 3 * dim>``) when the argument type knows its dimension at compile time, and the previous ``VectorMax``/``MatrixMax`` types otherwise.
  - The functions are now a two-layer API.

    - The concrete kernels moved into ``ipc::detail`` and are templated on the scalar and the dimension (``template <typename T, int dim>``, or just ``<typename T>`` for the 3D-only).
    - The public names in ``ipc`` are thin front ends templated on the argument expression types. They deduce ``T``, dispatch on the compile-time dimension when the arguments know it, and fall back to a single runtime branch on ``size()`` otherwise. Existing calls are unaffected.

  - Autodiff scalars are supported for the value functions only; passing one to a ``*_gradient``/``*_hessian`` or to a ``*_distance_type`` predicate is a compile-time or ``AUTO``-dispatch error rather than silently wrong output.
  - ``AUTO`` and the ``*_distance_type`` predicates are **not** available for batch scalars and throw ``std::invalid_argument``. The distance type is a per-lane property but the predicates return a single enum, so two lanes cannot report different closest features. Resolve the distance types scalar-side and group problems by type before batching.
  - ``edge_edge_closest_point`` and ``point_triangle_closest_point`` solve their 2×2 symmetric positive-definite system in closed form instead of with ``A.ldlt().solve()``, whose pivot is scalar control flow a batch cannot take per-lane.

    - Solve using Cramer's rule, which is a closed form for 2×2 systems. The determinant is computed in Kahan's fused multiply-add form to recover the rounding error of one product, so the solution stays accurate even when the two products cancel badly.
    - The pivot in ``LDLT`` loses the same digits as the naive determinant, so it is no more accurate than the closed form.
    - Measured against the exact solution of the same double inputs, the closed form and ``LDLT`` stay within about 2× of each other on well-conditioned systems, but at 1e-4 rad the closed form is accurate to 4e-17 relative where ``LDLT`` reaches only 2e-9.

- Templatize the barrier classes on the scalar type.

  - ``ipc::Barrier`` is now an alias for the class template ``ipc::BarrierBase<T>`` (defaulting to ``double``).
  - 💥 **[Breaking]** The concrete barriers are now class templates and must be spelled with explicit template arguments (e.g., ``ipc::ClampedLogBarrier<>``).
  - The free functions ``ipc::barrier``, ``ipc::barrier_first_derivative``, and ``ipc::barrier_second_derivative`` are now templates defaulting to ``double``.
  - Replace ``if``/``else``` branches in the barrier functions with ``select_lazy`` cascades, so a batch may carry lanes on either side of ``dhat``. Single scalar inputs still only evaluate the active branch.

- Add ``ipc::numext`` namespace containing an override for ``sqrt``, ``abs``, ``log``, ``fma``, and ``atan2``. For ``float`` and ``double`` they call ``std::``; for ``xsimd::batch<T>`` they call the corresponding ``xsimd`` function. This allows the templated distance and barrier functions to call ``numext::sqrt`` and friends without knowing whether they are operating on scalars or batches.
- 💥 **[Breaking]** ``xsimd`` and ``SIMD_CXX_FLAGS`` are now linked/applied ``PUBLIC`` rather than ``PRIVATE``. ``xsimd::default_arch`` is selected from each translation unit's own compiler flags, so a consumer built without the library's SIMD flags would name a *different* batch type than the one instantiated and fail to link. This means consumers are now compiled with the detected SIMD flags (typically ``-march=native``); disable ``IPC_TOOLKIT_WITH_SIMD`` if that is not wanted.
- Add the ``IPC_TOOLKIT_WITH_SCALABLE_CCD`` CMake option (default ``ON``) so Scalable CCD can be left out. Without it, :cpp:class:`ipc::SweepAndPrune` and :cpp:class:`ipc::SweepAndTiniestQueue` are not built, and ``create_broad_phase`` throws for ``SWEEP_AND_PRUNE`` and ``SWEEP_AND_TINIEST_QUEUE`` (`#328 <https://github.com/ipc-sim/ipc-toolkit/pull/328>`_).
- Add an optional ``initial_earliest_toi`` to :cpp:func:`ipc::Candidates::compute_collision_free_stepsize`, also in Python: the result is at most this value, and queries that cannot beat it stop early (`#324 <https://github.com/ipc-sim/ipc-toolkit/pull/324>`_).
- Move the ``SweepAndTiniestQueue`` stepsize into ``ipc::cuda::compute_scalable_ccd_collision_free_stepsize`` (`#324 <https://github.com/ipc-sim/ipc-toolkit/pull/324>`_). Its behavior changes:

  - Meshes Scalable CCD doesn't handle (2D, codimensional vertices, a collision filter, or per-primitive thickness) now run the CPU pipeline. Before, 2D threw, and codimensional vertices and collision filters were silently ignored.
  - The deprecated ``min_distance`` now reaches Scalable CCD.
  - The step is rescaled by the narrow phase's ``conservative_rescaling`` instead of a fixed 0.8, which is unchanged for the default :cpp:class:`ipc::TightInclusionCCD`.

Performance |:zap:|
~~~~~~~~~~~~~~~~~~~

- Assemble the contact Hessian into MeshFEMSparse :cite:p:`Mohammadian2026MeshFEM` block-CSC storage rather than triplets, and fold the mesh's DOF map into that scatter (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_).

  Evaluating the local per-collision Hessians was only 2–8% of ``Potential::hessian`` across the eight benchmark scenes; the rest was building triplets, sorting them inside ``setFromTriplets``, and multiplying by the selection matrix twice in ``to_full_dof``.

  .. figure:: https://github.com/user-attachments/assets/fdfb0d8f-e3ad-459f-88ae-bd2fea9b64a8
     :align: center

     Hessian assembly by stage. ``to_full_dof`` is absent from every MeshFEM bar because it is folded into the scatter, and local evaluation grows from a sliver to roughly half the bar — on the largest scenes the arithmetic is now the majority of the cost. Benchmarked on Apple Silicon, AppleClang 21, Release; median of three runs.

- The speed-up comes from four independent steps, each measured against the triplet baseline in the same run (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_).

  .. figure:: https://github.com/user-attachments/assets/32709ba8-4365-4826-a8e8-17d4abf7d71d
     :align: center

     Ablation of the four steps, applied successively. Benchmarked on Apple Silicon, AppleClang 21, Release; median of three runs.

  1. Fold ``to_full_dof`` into assembly (1.2–1.8×). When the DOF map is a plain selection matrix — which holds unless a custom displacement map was supplied — stencil vertex IDs are remapped during assembly and the two sparse products disappear. Non-selection maps fall back internally, so passing the new ``in_full_dof`` flag is always safe.
  2. Assemble into block-CSC rather than triplets (2.6–15.3×). A block sparsity pattern is built from the collision stencils, then local Hessians scatter into the value array through a sorted column-merge with per-column locks — no triplet construction and no ``setFromTriplets`` sort.
  3. Reuse the pattern across assemblies (3.2–24.8×). One assembler held across a Newton solve detects contact-set changes and rebuilds only when it must.
  4. Skip change detection when the caller asserts the set is unchanged (3.8–30.9×).

  Most of the win lands before any reuse. Reuse pays where pattern construction dominates and adds almost nothing on Rod-Twist, where detection costs about what a rebuild does — which is what the opt-in fast path in step 4 exists for.

- Share one gradient-assembly routine across all vector-assembly paths, picking its strategy per call from the problem shape (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_).

  Sparse contact buffers the local gradients in parallel and scatters them serially, costing one add per stencil slot; dense contact keeps per-thread accumulators and reduces them in parallel over DOF blocks. The crossover sits at roughly ``out_ndof`` > 4 × collisions.

  .. figure:: https://github.com/user-attachments/assets/aceb3cb7-367f-4266-8493-7b6a4685ed01
     :align: center

     Gradient assembly, before and after, with the strategy selected per scene. Benchmarked on Apple Silicon, AppleClang 21, Release; median of three runs.

- Replace the three 2×2 LDLT solves in ``ipc::point_triangle_distance_type`` with a closed form (`#249 <https://github.com/ipc-sim/ipc-toolkit/pull/249>`_).

  - Each edge lies in the triangle's plane, so the 2×2 Gram matrix is diagonal and the solve collapses to two guarded divisions.
  - Measured 10–13× faster standalone (104 → 8.6 ns) and 7.3× on the full AUTO distance query (93 → 12.8 ns).
  - An error study over 10.8 million configurations (uniform, needle, cap, near-collinear, degenerate, in-plane, and coordinate scales from 1e-50 to 1e+50) found zero classification changes outside triangles collinear to within 1e-11 of their own edge length.

- Dim-templated fixed-size kernels behind expression-templated front ends for the point-point, point-line, and point-edge distance functions and their gradients/Hessians, and for the ``normalization_*`` family (`#249 <https://github.com/ipc-sim/ipc-toolkit/pull/249>`_).

  - ``point_line_distance`` 8.2 → 2.3 ns (3.5×), ``point_edge_distance`` 18.1 → 5.2 ns (3.5×), ``point_point_distance_hessian`` up to 5×, ``normalization_and_jacobian`` 3.4×.
  - Mark small functions inline in the the header.

- Recovering the compile-time dimension in the tangent, closest-point, relative-velocity, and area kernels is worth 1.5–4.8× on the call site that dominates in practice (`#249 <https://github.com/ipc-sim/ipc-toolkit/pull/249>`_):

  .. list-table::
     :widths: 40 15 15 15
     :header-rows: 1
     :align: center
     :class: tight-table

     * - Benchmark
       - Before
       - After
       - Speedup
     * - point_edge_closest_point
       - 8.7 ns
       - 1.8 ns
       - 4.8x
     * - point_edge_closest_point, Vector3d
       - 4.7 ns
       - 1.7 ns
       - 2.8x
     * - point_edge_closest_point_jacobian
       - 14.9 ns
       - 6.2 ns
       - 2.4x
     * - point_point_relative_velocity
       - 5.5 ns
       - 1.4 ns
       - 3.9x
     * - point_point_relative_velocity_jacobian
       - 6.8 ns
       - 1.8 ns
       - 3.9x
     * - edge_length
       - 4.1 ns
       - 1.3 ns
       - 3.1x
     * - point_edge_tangent_basis
       - 7.1 ns
       - 4.2 ns
       - 1.7x
     * - point_triangle_tangent_basis
       - 7.7 ns
       - 5.0 ns
       - 1.5x

- Branch once on the dimension in ``EdgeVertexCandidate::compute_distance_gradient``/``_hessian`` so the statically sized kernels are selected (3.1× on the gradient).
- Move all cold ``throw`` bodies in the distance dispatch functions out of line behind ``[[noreturn]]`` helpers; constructing the exception inline consumed the caller's inlining budget (the single largest lever found: up to 2× by itself).
- Additive CCD recomputes each step's positions from the time of impact instead of accumulating them, which removes the drift and the long iteration tails it caused (`#324 <https://github.com/ipc-sim/ipc-toolkit/pull/324>`_).
- ``ipc::compute_collision_free_stepsize`` with :cpp:class:`ipc::cuda::LBVH` and :cpp:class:`ipc::AdditiveCCD` is 2.1–2.8× faster than the CPU pipeline for a full step on 24K–1.06M faces in ``double``, and up to 9× in ``float``, on an RTX 5080 (`#324 <https://github.com/ipc-sim/ipc-toolkit/pull/324>`_).

Bug Fixes |:bug:|
~~~~~~~~~~~~~~~~~

- PSD-project the mollified Hessian block when the mollifier is zero (`#244 <https://github.com/ipc-sim/ipc-toolkit/pull/244>`_).

  - ``NormalPotential::hessian()`` early-returned the block :math:`(\text{weight} \cdot f)\nabla^2 m` for exactly parallel edges (:math:`m = 0`) *without* projection, while every other path projects.
  - Positive weights leave the block PSD, so this was harmless until ``IMPROVED_MAX_APPROX`` introduced negative-weight collisions, which made the block negative-(semi)definite and the assembled "PSD-projected" Hessian non-PSD.
  - Because :math:`m = 0` is a global minimum of the mollifier, :math:`\nabla^2 m` is PSD and :math:`f(d) > 0`, so projecting the scalar weight is sufficient — no eigendecomposition needed.

Python |:snake:|
~~~~~~~~~~~~~~~~

- 💥 **[Breaking]** Rename the ``SmoothPotential`` class to ``SmoothContactPotential`` to match the C++ name (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_).
- Fill gaps that made the GCP and convergent-formulation tutorials impossible to follow from Python (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_):

  - Add ``SmoothCollisions.compute_adaptive_dhat``. Without it, adaptive dhat was unreachable even though ``build()`` accepts ``use_adaptive_dhat=True`` and requires this to be called first.
  - Add the ``SmoothContactParameters.adaptive_dhat_ratio`` property.
  - Add the ``BarrierPotential.stiffness`` and ``.use_physical_barrier`` properties, mirroring the C++ setters.

- Validate preconditions in the bindings instead of relying on the C++ ``assert``\ s, which are compiled out under ``NDEBUG`` and would let a release build silently accept a bad value (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_). ``BarrierPotential`` now raises ``ValueError`` for a non-positive or NaN ``dhat``/``stiffness`` and for a null barrier.
- Bind ``edge_triangle_intersection()``, returning an ``(intersects, u, v, t)`` tuple since Python has no out-parameters, and ``CollisionMesh.face_normals()``, returning an (#F × 3) array to match the other per-element accessors (`#245 <https://github.com/ipc-sim/ipc-toolkit/pull/245>`_). ``face_normals()`` raises ``ValueError`` on a 2D mesh rather than invoking undefined behavior.
- Add the ``ipctk.cuda`` submodule, mirroring the C++ ``ipc::cuda`` namespace, with ``ipctk.cuda.LBVH`` (``ipc::cuda::LBVH``) in CUDA builds (`#260 <https://github.com/ipc-sim/ipc-toolkit/pull/260>`_).

Documentation
~~~~~~~~~~~~~

- Update the tutorials to match the current API (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_). Every snippet is now verified: the C++ is extracted into a compile harness checked against the real headers, and the Python is run against a built ``ipctk``.

  - ``ipc::point_triangle_ccd`` and the other free narrow-phase functions are now methods on :cpp:class:`ipc::NarrowPhaseCCD` subclasses; ``<ipc/ccd/ccd.hpp>`` no longer exists.
  - The four ``*_nonlinear_ccd`` free functions are now :cpp:class:`ipc::NonlinearCCD` methods.
  - ``CollisionStencil::ccd`` takes stencil vertices rather than ``(vertices, edges, faces)``; use ``dof()`` to gather them.
  - ``TangentialCollisions::build`` no longer takes ``barrier_stiffness`` — stiffness now comes from the normal potential. The stale call still compiled in C++, silently binding ``barrier_stiffness`` to ``mu_s`` and ``mu`` to ``mu_k``.

- Correct the note on conservative CCD (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_). :cpp:class:`ipc::TightInclusionCCD` does not scale the returned time of impact in the normal path; it inflates the minimum separation the query stops at, capped at ``1e-4``, and only scales the TOI in the fallback taken when that query returns a TOI below ``SMALL_TOI``. Because the cap usually binds, changing ``conservative_rescaling`` often has no effect at all.
- Describe the narrow-phase alternatives accurately (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_).

  - ``InexactCCD`` is behind ``IPC_TOOLKIT_WITH_INEXACT_CCD``, which is off by default, so it is now marked opt-in.
  - All three methods compute their margin as :math:`d_\min + (1 - r)(d_0 - d_\min)`; only :cpp:class:`ipc::TightInclusionCCD` caps the second term, which is why it reports a time of impact closer to the exact one.
  - :cpp:class:`ipc::AdditiveCCD` is over 100× faster and reliable in practice; it does not account for rounding error in its distance computations, but the default 10% margin is large enough to avoid false negatives, at the cost of a less accurate time of impact and more false positives.

- Add MeshFEM :cite:p:`Mohammadian2026MeshFEM` to the gallery.

Refactor
~~~~~~~~

- Replace the duplicate squared-distance implementations in ``ipc/smooth_contact/distance/`` (``point_point_sqr_distance``, ``point_line_sqr_distance``, ``line_line_sqr_distance``, ``edge_edge_sqr_distance``, ``point_plane_sqr_distance``, ``point_triangle_sqr_distance``) with the now-templated functions from ``ipc/distance/``.

Miscellaneous
~~~~~~~~~~~~~

- Add ``MeshFEMCore`` and ``MeshFEMSparse`` :cite:p:`Mohammadian2026MeshFEM` as dependencies, fetched with CPM (`#246 <https://github.com/ipc-sim/ipc-toolkit/pull/246>`_). Both are MIT licensed and build as small static targets — matrix data structures and assembly routines, without sparse direct solvers.
- Take the ``distance_squared`` functor of the private ``AdditiveCCD::additive_ccd`` helper as a template parameter rather than a ``std::function`` (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_).
- Fix stale ``IPC_TOOLKIT_CCD_BENCHMARK_DIR`` and ``IPC_TOOLKIT_CCD_NEW_BENCHMARK_DIR`` references in the CMake status messages; the cache variables are ``IPC_TOOLKIT_TESTS_CCD_BENCHMARK_DIR`` and ``IPC_TOOLKIT_TESTS_NEW_CCD_BENCHMARK_DIR`` (`#248 <https://github.com/ipc-sim/ipc-toolkit/pull/248>`_).
- Bump libigl from ``v2.6.0`` to ``v2.6.4`` (`#333 <https://github.com/ipc-sim/ipc-toolkit/pull/333>`_).

v1.6.2 (December 15, 2026)
--------------------------

This patch release backports fixes and small, non-breaking additions from ``main``.

Highlights
~~~~~~~~~~

- Fix the Linux wheels crashing with ``Illegal instruction`` on CPUs without AVX-512. The wheels were built with ``-march=native`` on whichever runner built them. They now target x86-64-v3 (AVX2, FMA, BMI1/2) on Linux and the Apple M1 on macOS (issue `#316 <https://github.com/ipc-sim/ipc-toolkit/issues/316>`_, `#272 <https://github.com/ipc-sim/ipc-toolkit/pull/272>`_, `#317 <https://github.com/ipc-sim/ipc-toolkit/pull/317>`_).
- On a CPU that lacks instructions the extension was compiled for, ``import ipctk`` now raises an ``ImportError`` naming them instead of crashing. ``ipctk`` is now a package wrapping the compiled ``ipctk._ipctk``, and its public names are unchanged (`#318 <https://github.com/ipc-sim/ipc-toolkit/pull/318>`_).
- Update Tight-Inclusion to v1.1.1. Tight-Inclusion 1.1 makes bucket depth-first search the default root-finding method of ``ticcd::edgeEdgeCCD`` and ``ticcd::vertexFaceCCD``, so :cpp:class:`ipc::TightInclusionCCD` now uses it (`#313 <https://github.com/ipc-sim/ipc-toolkit/pull/313>`_).

Bug Fixes
~~~~~~~~~

- Find plane-vertex contacts up to the full activation distance instead of half of it, and honor ``min_distance`` in point-plane CCD (`#315 <https://github.com/ipc-sim/ipc-toolkit/pull/315>`_).
- Apply the collision filter by mesh vertex id in the codimensional broad-phase passes. Before, it was applied to the wrong vertices (`#303 <https://github.com/ipc-sim/ipc-toolkit/pull/303>`_).
- Fix an out-of-bounds read in ``ipc::SmoothCollisionTemplate::core_vertex_ids``, which now returns one id per core point (`#284 <https://github.com/ipc-sim/ipc-toolkit/pull/284>`_).
- Stop :cpp:func:`ipc::logger` from registering its default logger in spdlog's global registry, which threw when two shared libraries embedded the toolkit (`#294 <https://github.com/ipc-sim/ipc-toolkit/pull/294>`_).

Additions
~~~~~~~~~

- Add ``ipc::PI``, ``ipc::sinc`` (for doubles and filib intervals), ``ipc::nearest_rotation``, and a 2D scalar overload of :cpp:func:`ipc::cross_product_matrix` (`#291 <https://github.com/ipc-sim/ipc-toolkit/pull/291>`_).
- Add :cpp:func:`ipc::write_candidates_obj` in ``<ipc/io/write_candidates_obj.hpp>`` and :cpp:func:`ipc::Candidates::write_obj`. ``ipc::save_obj`` and ``Candidates::save_obj`` still work but are deprecated (`#292 <https://github.com/ipc-sim/ipc-toolkit/pull/292>`_).

Build and CI
~~~~~~~~~~~~

- Fix building as a subproject of a CUDA-enabled parent project, and update Scalable CCD to keep the parent's ``CMAKE_CUDA_ARCHITECTURES`` (`#308 <https://github.com/ipc-sim/ipc-toolkit/pull/308>`_).
- Fix the build presets building Debug with multi-config generators (`#309 <https://github.com/ipc-sim/ipc-toolkit/pull/309>`_).
- Build wheels for Python 3.11–3.15 and drop Python 3.10, which reached end of life (`#299 <https://github.com/ipc-sim/ipc-toolkit/pull/299>`_).
- Stop the wheels from installing the C++ sources as a top-level ``ipc`` package (`#318 <https://github.com/ipc-sim/ipc-toolkit/pull/318>`_).

Documentation
~~~~~~~~~~~~~

- Update the tutorials to match the current API (`#247 <https://github.com/ipc-sim/ipc-toolkit/pull/247>`_).
- Restyle the docs tables as cards (`#295 <https://github.com/ipc-sim/ipc-toolkit/pull/295>`_).
- Move the example notebook into ``python/examples`` (`#296 <https://github.com/ipc-sim/ipc-toolkit/pull/296>`_).

v1.6.1 (October 21, 2026)
-------------------------

This patch release backports non-API-breaking fixes and additions from ``main``.

Highlights
~~~~~~~~~~

- Add :cpp:func:`ipc::CollisionMesh::set_vertex_areas` and :cpp:func:`ipc::CollisionMesh::set_edge_areas` (the ``vertex_areas`` and ``edge_areas`` properties in Python) to supply custom collision weights, e.g., :math:`2\pi R \, ds` for axisymmetric models. Areas must be finite and non-negative; collisions with zero weight are dropped. Custom areas do not support shape derivatives (`#273 <https://github.com/ipc-sim/ipc-toolkit/pull/273>`_, issue `#266 <https://github.com/ipc-sim/ipc-toolkit/issues/266>`_).
- Fix missing PSD projection of mollified :math:`m \le 0` Hessian blocks (`#244 <https://github.com/ipc-sim/ipc-toolkit/pull/244>`_).
- Expose the :math:`u`, :math:`v`, and :math:`t` coordinates of an edge–triangle intersection and add :cpp:func:`ipc::CollisionMesh::face_normals` (`#245 <https://github.com/ipc-sim/ipc-toolkit/pull/245>`_).
- Fix a memory leak in the CUDA code by updating Scalable CCD (`#261 <https://github.com/ipc-sim/ipc-toolkit/pull/261>`_).

CUDA
~~~~

- Fix CUDA architecture selection and optimize the LBVH Morton codes (`#252 <https://github.com/ipc-sim/ipc-toolkit/pull/252>`_).

Build and CI
~~~~~~~~~~~~

- Fall back to the `GitHub mirror <https://github.com/eigen-mirror/eigen>`_ when cloning Eigen from GitLab fails (`#277 <https://github.com/ipc-sim/ipc-toolkit/pull/277>`_).
- Fix CMake options being forced in the cache (`#268 <https://github.com/ipc-sim/ipc-toolkit/pull/268>`_).
- Key the CUDA, Python, and coverage ccaches on the CPU (`#267 <https://github.com/ipc-sim/ipc-toolkit/pull/267>`_).
- Drop ccache from the docs build (`#270 <https://github.com/ipc-sim/ipc-toolkit/pull/270>`_).
- Publish to PyPI with Trusted Publishing for provenance attestations (`#278 <https://github.com/ipc-sim/ipc-toolkit/pull/278>`_).

v1.6.0 (July 14, 2026)
----------------------

Highlights
~~~~~~~~~~

- **LBVH is now the default broad phase**, replacing HashGrid. Combined with this release's LBVH optimizations, it is roughly 2× faster than the (now-removed) SimpleBVH and, because HashGrid scales poorly, several-fold faster (≈6–8× on large benchmark scenes) than the previous default (`#212 <https://github.com/ipc-sim/ipc-toolkit/pull/212>`_).
- Add analytic plane-vertex collisions (`#216 <https://github.com/ipc-sim/ipc-toolkit/pull/216>`_).
- Add anisotropic friction by `@antoinebou12 <https://github.com/antoinebou12>`_ (`#210 <https://github.com/ipc-sim/ipc-toolkit/pull/210>`_).
- Add barrier stiffness (:math:`\kappa`) to :cpp:class:`ipc::BarrierPotential` and simplify the tangential API (`#215 <https://github.com/ipc-sim/ipc-toolkit/pull/215>`_).
- Add composable collision filters (`#235 <https://github.com/ipc-sim/ipc-toolkit/pull/235>`_).

Broad Phase
~~~~~~~~~~~

- Set the default broad phase to :cpp:class:`ipc::LBVH` (`#212 <https://github.com/ipc-sim/ipc-toolkit/pull/212>`_).

  - LBVH outperforms the previous default (HashGrid) and all other methods across a range of scenes. On the benchmark scenes below it is ~1.5× faster than SimpleBVH (the fastest existing method) at baseline; with this release's pruning and bottom-up-build optimizations that grows to roughly 2× faster than SimpleBVH and ~6–8× faster than HashGrid.

  .. figure:: https://github.com/user-attachments/assets/7a15bef6-24cd-4b79-9fbd-079f4dd8e431
     :align: center

     Total broad-phase performance across methods; LBVH is roughly 1.5× faster than the fastest existing method. Benchmarked on an Apple M2 Max (12 cores).

- Remove the SimpleBVH dependency and the deprecated ``BVH`` broad phase (`#213 <https://github.com/ipc-sim/ipc-toolkit/pull/213>`_).

  .. figure:: https://github.com/user-attachments/assets/71cd90ce-4097-4a2d-a48a-11672029396e
     :align: center

     LBVH construction is more than 3× faster than the removed BVH method. Benchmarked on an Apple M2 Max (12 cores).

- Add rightmost-leaf pruning to LBVH self-collision traversal, skipping subtrees fully left of the query. 39% average speed-up in edge-edge traversal across benchmark scenes (`#222 <https://github.com/ipc-sim/ipc-toolkit/pull/222>`_).

  - Also fixes three bugs in the OGC edge-edge feasibility check.

- Optimize LBVH construction with a single bottom-up pass :cite:`Apetrei2014FastAS`, building the hierarchy and bounding boxes simultaneously instead of the two-pass build of :cite:t:`Karras2012HPG`. Up to 10% faster to build (`#230 <https://github.com/ipc-sim/ipc-toolkit/pull/230>`_).

  .. figure:: https://github.com/user-attachments/assets/3f447f8f-210c-4873-8b32-965250b3ffa6
     :align: center

     Bottom-up :cite:`Apetrei2014FastAS` vs. two-pass :cite:`Karras2012HPG` LBVH construction, benchmarked on an Apple M3 Pro (11 cores).

- Refactor the AABB, HashGrid, and LBVH parallel loops to use ``tbb::parallel_for`` with index ranges directly (`#228 <https://github.com/ipc-sim/ipc-toolkit/pull/228>`_).

New Features |:rocket:|
~~~~~~~~~~~~~~~~~~~~~~~

- 💥 **[Breaking]** Add barrier stiffness and simplify the tangential API in `#215 <https://github.com/ipc-sim/ipc-toolkit/pull/215>`_

  - Add a barrier stiffness :math:`\kappa` to :cpp:class:`ipc::BarrierPotential`: new constructors, member, and getter/setter, scaling the potential, gradient, and Hessian by :math:`\kappa`.
  - Remove the redundant ``normal_stiffness`` parameter from the tangential collision constructors and :cpp:class:`ipc::TangentialPotential` interfaces, updating all call sites and Python bindings.

- Add analytic plane-vertex collision support in `#216 <https://github.com/ipc-sim/ipc-toolkit/pull/216>`_

  - Add :cpp:class:`ipc::PlaneVertexCandidate` and normal and tangential plane-vertex collisions, integrated into the collision builders.
  - Add :cpp:member:`ipc::CollisionMesh::planes` (a list of ``Eigen::Hyperplane<double, 3>``) to represent infinite analytic planes such as a ground plane, with Python bindings.
  - Remove the old ``implicits`` module.

- Add anisotropic friction by `@antoinebou12 <https://github.com/antoinebou12>`_ in `#210 <https://github.com/ipc-sim/ipc-toolkit/pull/210>`_

  - Per-contact tangent-space velocity scaling and optional :cite:t:`Erleben2019Matchstick` "matchstick" direction-dependent static/kinetic coefficients.
  - Direction-dependent coefficients are lagged: refresh with :cpp:func:`ipc::TangentialCollisions::update_lagged_anisotropic_friction_coefficients` after ``build`` and whenever the lagged state changes.
  - Default behavior remains isotropic. The directional model is active only in the 2D tangent space of 3D simulations.
  - Tutorial available `here <https://ipctk.xyz/tutorials/advanced_friction.html>`__.

- Implement the Gauss-Newton preconditioner from :cite:t:`Shen2024Preconditioned` in `#221 <https://github.com/ipc-sim/ipc-toolkit/pull/221>`_

  - Add :cpp:class:`ipc::CollisionStencil` distance-vector utilities (``compute_distance_vector``, ``compute_distance_vector_jacobian``, and diagonal/Jacobian-contraction helpers).
  - Add cumulative :cpp:class:`ipc::NormalPotential` Gauss-Newton routines (diagonal and quadratic form), parallelized with TBB.
  - Exposed in the Python bindings with unit tests.

- Add the Planar Divide-and-Truncate (Planar-DAT) trust-region filter for OGC :cite:t:`Chen2026DivideAndTruncate` in `#228 <https://github.com/ipc-sim/ipc-toolkit/pull/228>`_

  - :cpp:func:`ipc::ogc::TrustRegion::planar_filter_step` is a direction-aware alternative to isotropic filtering: it computes a division plane per collision pair and truncates only motion toward the opposing primitive, reducing artificial damping and deadlock in dense-contact scenarios.
  - Available in both C++ and Python.
  - Tutorial available `here <https://ipctk.xyz/tutorials/ogc.html>`__.

- Add composable collision filters in `#235 <https://github.com/ipc-sim/ipc-toolkit/pull/235>`_

  - New :cpp:class:`ipc::CollisionFilter` (C++ and Python) wraps any ``bool(int, int)`` callable and composes via ``|`` (union), ``&`` (intersection), and ``!`` (negation).
  - Factory functions for common cases: ``make_vertex_patches_filter``, ``make_static_obstacle_filter``, ``make_codim_cross_filter``, and ``make_connected_components_filter``.
  - The `FAQ <https://ipctk.xyz/tutorials/faq.html>`__ is rewritten to document the new system with C++ and Python examples.

- Add support for nonmanifold smooth edges in `#223 <https://github.com/ipc-sim/ipc-toolkit/pull/223>`_

  - Generalize the ``Edge3`` primitive and ``smooth_edge3_term`` (and its derivatives) to an arbitrary number of adjacent faces.
  - Change ``edges_to_faces`` from a fixed-size matrix to a vector of vectors and increase ``N_EDGE_NEIGHBORS_3D`` from 4 to 6.

API Changes |:wrench:|
~~~~~~~~~~~~~~~~~~~~~~

- Configurable derivative layout in `#217 <https://github.com/ipc-sim/ipc-toolkit/pull/217>`_

  - Add a ``VERTEX_DERIVATIVE_LAYOUT`` constant to ``ipc/config.hpp`` and parameterize the gradient, sparse-gradient, Hessian-triplet, and Jacobian-triplet assembly helpers with an optional row- or column-major global ordering (defaulting to ``VERTEX_DERIVATIVE_LAYOUT``).

- 💥 **[Breaking]** Update the local 3rd-order tensor Jacobian layout in `#219 <https://github.com/ipc-sim/ipc-toolkit/pull/219>`_

  - Store 3rd-order tensors as matrices following the convention in "Dynamic Deformables" :cite:p:`Kim2022DynamicDeformables`, easing tensor contractions in the chain rule.
  - Rename the relative-velocity API from ``*_matrix``/``*_matrix_jacobian`` to ``*_jacobian``/``*_dx_dbeta`` across C++, Python, and documentation.

- 💥 **[Breaking]** Refactor the nonlinear CCD into a :cpp:class:`ipc::NonlinearCCD` class in `#218 <https://github.com/ipc-sim/ipc-toolkit/pull/218>`_

  - Encapsulate the point-point, point-edge, edge-edge, and point-triangle nonlinear CCD methods, replacing the previous free-function API.
  - Update signatures to take ``Eigen::ConstRef`` and adjust the conservative-rescaling parameter handling.

Bug Fixes |:bug:|
~~~~~~~~~~~~~~~~~

- Use a relative ``PARALLEL_THRESHOLD`` in ``edge_edge_distance_type`` to correctly classify nearly-collinear coplanar edges, and add defensive guards for mollified collisions at :math:`d=0`; adds a regression test (`#225 <https://github.com/ipc-sim/ipc-toolkit/pull/225>`_).
- Fix a 2D GCP bug caused by a trivially loose ``Edge2`` active check by `@udaykusupati <https://github.com/udaykusupati>`_ in `#227 <https://github.com/ipc-sim/ipc-toolkit/pull/227>`_.
- Skip the edge-edge planar filter for nearly-parallel edges with negligible approach velocity to avoid spurious truncation (`#232 <https://github.com/ipc-sim/ipc-toolkit/pull/232>`_).
- Fix MSVC duplicate-symbol errors for ``PrimitiveDistance`` by adding explicit specialization declarations (`#237 <https://github.com/ipc-sim/ipc-toolkit/pull/237>`_).
- Fix two bugs in the mollified edge-edge shape derivative (a wrong gradient factor and a missing outer-product term) by `@Huangzizhou <https://github.com/Huangzizhou>`_ in `#239 <https://github.com/ipc-sim/ipc-toolkit/pull/239>`_.

Profiling |:stopwatch:|
~~~~~~~~~~~~~~~~~~~~~~~

- Add fine-grained profiling instrumentation throughout, recording only on the main thread (`#233 <https://github.com/ipc-sim/ipc-toolkit/pull/233>`_).
- Add an optional Tracy frame profiler via the ``IPC_TOOLKIT_WITH_TRACY`` CMake option (`#234 <https://github.com/ipc-sim/ipc-toolkit/pull/234>`_).
- Record profiler data on the TBB arena coordinator thread rather than by main-thread ID (`#236 <https://github.com/ipc-sim/ipc-toolkit/pull/236>`_).

Python |:snake:|
~~~~~~~~~~~~~~~~

- Allow the thread limit to be set globally via the ``TBB_NUM_THREADS`` environment variable, applied on import of ``ipctk`` (`#242 <https://github.com/ipc-sim/ipc-toolkit/pull/242>`_).
- Add the ``IPCTK_WITH_SIMD`` environment variable to disable SIMD in Python builds (`#231 <https://github.com/ipc-sim/ipc-toolkit/pull/231>`_).

Miscellaneous
~~~~~~~~~~~~~

- Replace the ``maybe_parallel_for`` wrapper with direct ``tbb::parallel_for`` and ``tbb::enumerable_thread_specific`` (`#214 <https://github.com/ipc-sim/ipc-toolkit/pull/214>`_).
- Clean up the closest-point auto-generated code (`#220 <https://github.com/ipc-sim/ipc-toolkit/pull/220>`_).
- Update GitHub Actions to the latest major versions (`#224 <https://github.com/ipc-sim/ipc-toolkit/pull/224>`_).
- Disable pedantic and unneeded MSVC compiler warnings.
- Strip notebook outputs and add an ``nbstripout`` pre-commit hook (`#240 <https://github.com/ipc-sim/ipc-toolkit/pull/240>`_).
- Updated dependencies:

  - Bump finite-diff from ``v1.0.3`` to ``v1.0.4``

v1.5.0 (Febuary 5, 2026)
------------------------

Highlights
~~~~~~~~~~

- Implement "Geometric Contact Potential" :cite:t:`Huang2025GCP` by `@Huangzizhou <https://github.com/Huangzizhou>`_ in `#191 <https://github.com/ipc-sim/ipc-toolkit/pull/191>`_
- Implement "Offset Geometric Contact" :cite:t:`Chen2025Offset` by `@zfergus <https://github.com/zfergus>`_ in `#192 <https://github.com/ipc-sim/ipc-toolkit/pull/192>`_
- Implement fully parallel LBVH Broad Phase by `@zfergus <https://github.com/zfergus>`_ in `#188 <https://github.com/ipc-sim/ipc-toolkit/pull/188>`_
- Add geometry utilities for collision normals, signed distances, and dihedral angles with gradients and Hessians.

New Formulations
~~~~~~~~~~~~~~~~

- **Geometric Contact Potential (GCP)** by `@Huangzizhou <https://github.com/Huangzizhou>`_ in `#191 <https://github.com/ipc-sim/ipc-toolkit/pull/191>`_

  - The implementation includes the collision and friction potential with gradients and Hessians.
  - Tutorial available `here <https://ipctk.xyz/tutorials/gcp.html>`__.

- **Offset Geometric Contact (OGC)** by `@zfergus <https://github.com/zfergus>`_ in `#192 <https://github.com/ipc-sim/ipc-toolkit/pull/192>`_

  - OGC is a penetration-free contact model that replaces continuous collision detection (CCD) with a trust-region-based approach.
  - **New Namespace:** Introduced ``ipc::ogc`` to encapsulate OGC-specific functionality.
  - **Trust Region Implementation:**

    - Added ``TrustRegion`` class (``trust_region.hpp``, ``trust_region.cpp``) to manage per-vertex conservative bounds.
    - Implemented ``warm_start_time_step`` to initialize the trust region and handle initial predictions.
    - Implemented ``filter_step`` to scale optimization steps ensuring vertices stay within safe bounds.
    - Implemented ``update`` and ``update_if_needed`` to dynamically resize trust regions based on motion.

  - **Feasible Region Logic:**

    - Added ``feasible_region.hpp`` and ``feasible_region.cpp`` containing geometric predicates (e.g., ``check_vertex_feasible_region``, ``is_edge_edge_feasible``) to verify if primitives are within valid non-penetrating regions.
    - Integrated feasible region checks into the ``NormalCollisions`` class to filter out invalid collision candidates. Enabled via ``set_collision_set_type(NormalCollisions::CollisionSetType::OGC)``.

  - **Step Scaling:** Unlike the original paper's projection method, ``TrustRegion::filter_step`` scales the descent direction :math:`\beta` to keep vertices on the trust region boundary. This preserves the descent direction, ensuring compatibility with line-search-based solvers.
  - Tutorial available `here <https://ipctk.xyz/tutorials/ogc.html>`__.

Broad Phase
~~~~~~~~~~~

- Parallel CPU LBVH implementation by `@zfergus <https://github.com/zfergus>`_ in `#188 <https://github.com/ipc-sim/ipc-toolkit/pull/188>`_

  - New broad phase collision detection method with memory optimizations on the AABB structure.
  - LBVH Broad Phase:

    - Implemented ``LBVH`` class in ``src/ipc/broad_phase/lbvh.hpp``, providing a Linear Bounding Volume Hierarchy method for broad phase collision detection.
    - Fully parallel build and traversal routines using Intel TBB.
    - SIMD optimizations for AABB overlap tests.
    - Faster than the existing BVH method and all other broad phase methods in IPC Toolkit for large scenes.

      - More than 3x faster to build.
      - Up to 1.5x faster for candidate detection.

    - Added ``python/examples/lbvh.py`` to demonstrate usage and visualization.

  - ⚡ Enhancements

    - Performance Optimizations:

      - Added ``DefaultInitAllocator`` to reduce overhead when allocating large arrays of POD types.
      - Replaced ``std::vector<AABB>`` with ``std::vector<AABB, DefaultInitAllocator<AABB>>``.
      - Memory Optimization:

        - Switched ``AABB::min`` and ``AABB::max`` from ``ArrayMax3d`` to ``Eigen::Array3d``.
        - Result: Reduces ``sizeof(AABB)`` from 76 to 64 bytes, allowing AABB to fit into a single cache line (assuming 64-byte lines).

      - Replaced hardware rounding in ``AABB::conservative_inflation`` with software rounding using ``std::nextafter``.

  - 💥 Breaking Changes

    - API & Structural Changes:

      - Moved dimension variable: Removed dim from ``AABB`` and moved it to ``BroadPhase`` to handle 2D/3D data more cleanly. ``dim`` is now set in ``BroadPhase::build``.
      - Handle 2D data by setting AABB's z-components to zero.
      - Constructor Removal: Removed the AABB default constructor and the initialization of ``AABB::vertex_ids``.
      - Type Change: Changed ``to_3D`` in ``ipc/utils/eigen_ext.hpp`` to operate on ``Eigen::Array`` types instead of ``Eigen::Vector``.
      - Deprecated ``BVH`` class in favor of the new ``LBVH`` class for better performance on large scenes.

- Refactor BroadPhase to Build from Vertex Boxes Directly in `#187 <https://github.com/ipc-sim/ipc-toolkit/pull/187>`_
- Rename ``sweep_and_tiniest_queue.cpp`` to ``.cu`` file by `@iiiian <https://github.com/iiiian>`_ in `#203 <https://github.com/ipc-sim/ipc-toolkit/pull/203>`_
- Fix vertex id assignment by `@iiiian <https://github.com/iiiian>`_ in `#204 <https://github.com/ipc-sim/ipc-toolkit/pull/204>`_

  - Fix vertex id assignment logic in ``SweepAndTiniestQueue``.

- Replace optional ``const shared_ptr<BroadPhase>&`` parameters with ``BroadPhase*`` in `#205 <https://github.com/ipc-sim/ipc-toolkit/pull/205>`_

  - Change ``make_default_broad_phase`` to return a ``unique_ptr``

- Pass parameters to Scalable CCD Narrow-Phase by `@antoinebou12 <https://github.com/antoinebou12>`_ in `#208 <https://github.com/ipc-sim/ipc-toolkit/pull/208>`_

  - Replace hardcoded ``TightInclusionCCD::DEFAULT_TOLERANCE`` and ``TightInclusionCCD::DEFAULT_MAX_ITERATION`` with ``narrow_phase.tolerance`` and ``narrow_phase.tolerance`` if passed a ``TightInclusionCCD`` object.
  - If ``narrow_phase_ccd`` is not a ``TightInclusionCCD`` instance, we fall back to default values to preserve backward compatibility.

- Add SIMD support via ``xsimd`` library in `#207 <https://github.com/ipc-sim/ipc-toolkit/pull/207>`_

  - Cross-platform SIMD (Single Instruction, Multiple Data) support using the ``xsimd`` library in the LBVH code.
  - Update the ``IPC_TOOLKIT_WITH_SIMD`` to be enabled by default, and improve CMake logic to detect SIMD capabilities and configure the build accordingly.
  - Disable Eigen's internal vectorization to avoid crashes on Linux.

Math and Geometry Utilities
~~~~~~~~~~~~~~~~~~~~~~~~~~~

- Add normal computation and Jacobian methods for collision candidates in `#182 <https://github.com/ipc-sim/ipc-toolkit/pull/182>`_
- Collect normal utilities into ``geometry/normal`` files in `#197 <https://github.com/ipc-sim/ipc-toolkit/pull/197>`_
- Organize geometry and math utilities into ``geometry`` and ``math`` folders in `#198 <https://github.com/ipc-sim/ipc-toolkit/pull/198>`_
- Add signed distance computations for point-plane, point-line, and line-line geometries in `#206 <https://github.com/ipc-sim/ipc-toolkit/pull/206>`_
- Optimized edge_edge_mollifier.cpp with FMA operator in gradient calculations.

Miscellaneous
~~~~~~~~~~~~~

- Updated dependencies:

  - Bump Abseil from ``20250512.1`` to ``20260107.0``
  - Bump Catch2 from ``v3.8.1`` to ``v3.12.0``
  - Bump Eigen from ``3.4.0`` to ``5.0.1``
  - Bump JSON from ``v3.11.2`` to ``v3.12.0``
  - Bump libigl from ``89267b4a80b1904de3f6f2812a2053e5e9332b7e`` to ``v2.6.0``
  - Bump TBB from ``v2022.1.0`` to ``v2022.3.0``
  - Bump Pybind11 from ``v2.13.1`` to ``v3.0.1``
  - Bump robin-map from ``v1.4.0`` to ``v1.4.1``
  - Bump spdlog from ``v1.15.3`` to ``v1.17.0``

- Make most dependencies private

  - Added a figure for default dependencies of the ``ipc::toolkit`` library: https://ipctk.xyz/about/dependencies.html
  - Refactored ``BVH`` class to use unique_ptr to hide ``SimpleBVH``
  - Updated Sweep and Prune and Sweep and Tiniest Queue classes to use a Pimpl pattern for encapsulation.
  - Mark ``tsl::robin_map`` and ``absl::hash`` as private dependencies in CMake. Update the dependency documentation accordingly.
  - Convert ``SpatialHash`` to PImpl idiom to hide ``tsl::robin_map`` and ``absl::hash`` from the public API.

- Add Clang Tidy check

  - Added a ``.clang-tidy`` configuration file with a comprehensive set of checks, exclusions, naming conventions, and options to enforce modern C++ practices and treat all warnings as errors.
  - Introduced a GitHub Actions workflow (``.github/workflows/clang-tidy-check.yml``) to automatically run Clang-Tidy on relevant files for every push and pull request, improving code quality and review automation.
- Simplify CMake CUDA setup by `@iiiian <https://github.com/iiiian>`_ in `#201 <https://github.com/ipc-sim/ipc-toolkit/pull/201>`_
  - Disable CUDA builds by default.
  - Bump CMake minimum version to ``3.24`` to support ``CMAKE_CUDA_ARCHITECTURES="native"``

- Add performance profiling utilities in `#188 <https://github.com/ipc-sim/ipc-toolkit/pull/188>`_

  - Added a (optional) profiler utility (``src/ipc/utils/profiler.hpp``) to measure/record metrics with CSV output support.
  - Added Nlohmann JSON as a dependency for profiler storage.
  - Use ``IPC_TOOLKIT_WITH_PROFILER`` CMake option to enable/disable profiling.

- Refactor to use ``Eigen::ConstRef`` for vertices in `#200 <https://github.com/ipc-sim/ipc-toolkit/pull/200>`_

v1.4.0 (July 22, 2025)
----------------------

Highlights
~~~~~~~~~~

- Add adhesion potentials for sticky interactions, allowing for more realistic simulations of contact between objects.

  - Based on the paper "Augmented Incremental Potential Contact for Sticky Interactions" by :cite:t:`Fang2023AugmentedStickyInteractions`

- Implement new barrier functions from the literature.

  - :cpp:class:`ipc::NormalizedClampedLogBarrier`: unit-less clamped log barrier function.
  - :cpp:class:`ipc::ClampedLogSqBarrier`: clamped log barrier with a quadratic log term from :cite:`Huang2024GIPC`
  - :cpp:class:`ipc::CubicBarrier`: cubic barrier function from :cite:`Ando2024Cubic`

- Add support for separate static and kinetic coefficients in tangential collisions.

What's Changed
~~~~~~~~~~~~~~

- Adhesion in `#85 <https://github.com/ipc-sim/ipc-toolkit/pull/85>`_

  - Implement the adhesion potentials from "Augmented Incremental Potential Contact for Sticky Interactions" :cite:t:`Fang2023AugmentedStickyInteractions`
  - Files moved from `ipc/friction <https://github.com/ipc-sim/ipc-toolkit/tree/v1.3.1/src/ipc/friction>`_ to generic `ipc/tangential <https://github.com/ipc-sim/ipc-toolkit/tree/v1.4.0/src/ipc/tangential>`_ and `ipc/collisions/tangential <https://github.com/ipc-sim/ipc-toolkit/tree/v1.4.0/src/ipc/collisions/tangential>`_ folders.
  - Renamed ``Collision`` classes to :cpp:class:`ipc::NormalCollision`
  - Renamed ``FrictionCollision`` classes to :cpp:class:`ipc::TangentialCollision`
  - Renamed ``DistanceBasedPotential`` to :cpp:class:`ipc::NormalPotential`

    - Added :cpp:func:`ipc::NormalPotential::force_magnitude` and :cpp:func:`ipc::NormalPotential::force_magnitude_gradient` methods

  - Added :cpp:class:`ipc::TangentialPotential` parent class to :cpp:class:`ipc::FrictionPotential` and :cpp:class:`ipc::TangentialAdhesionPotential`
  - `Tutorial <https://ipctk.xyz/tutorials/adhesion.html>`_ added by `@antoinebou12 <https://github.com/antoinebou12>`_ in `#144 <https://github.com/ipc-sim/ipc-toolkit/pull/144>`_
  - Use normal potential in tangential collisions by `@maxpaik16 <https://github.com/maxpaik16>`_ in `#142 <https://github.com/ipc-sim/ipc-toolkit/pull/142>`_

    - Replaces the ``const BarrierPotential&`` parameter with a ``const NormalPotential&``
    - This allows tangential adhesion to be properly set up in simulation.

- Add :cpp:class:`ipc::NormalizedClampedLogBarrier` in `#143 <https://github.com/ipc-sim/ipc-toolkit/pull/143>`_
- Add :cpp:member:`ipc::AdditiveCCD::max_iterations` parameter in `#145 <https://github.com/ipc-sim/ipc-toolkit/pull/145>`_
- Add cubic barrier with elasticity-inclusive dynamic stiffness in `#148 <https://github.com/ipc-sim/ipc-toolkit/pull/148>`_

  - Implement the cubic barrier and elasticity-inclusive dynamic stiffness from :cite:`Ando2024Cubic`
  - Implement :math:`log^2`-barrier from GIPC :cite:`Huang2024GIPC`
  - Add :cpp:func:`ipc::CollisionStencil::compute_coefficients` -- computes the coefficients :math:`\vec{c}` s.t. :math:`d(x) = \Vert \sum c_i x_i\Vert^2`
  - Add :cpp:func:`ipc::CollisionStencil::compute_distance` taking :math:`V`, :math:`E`, :math:`F` directly

- Replace ``BroadPhaseMethod`` enum with ``shared_ptr<BroadPhase>`` in `#152 <https://github.com/ipc-sim/ipc-toolkit/pull/152>`_

  - Python BroadPhase in `#155 <https://github.com/ipc-sim/ipc-toolkit/pull/155>`_

- Remove ``ContinuousCollisionCandidate`` inheritance in `#156 <https://github.com/ipc-sim/ipc-toolkit/pull/156>`_

  - Replace it with the :cpp:class:`ipc::CollisionStencil` class.

- Replace ``const Eigen::Matrix&`` with ``Eigen::ConstRef<Matrix>`` in `#157 <https://github.com/ipc-sim/ipc-toolkit/pull/157>`_

  - This allows for more efficient passing of matrices to functions.

- Separate Static and Kinetic Coefficients of Friction in `#177 <https://github.com/ipc-sim/ipc-toolkit/pull/177>`_

  - Enhancements to tangential collision handling by distinguishing between static and kinetic friction coefficients (``mu_s`` and ``mu_k``) and implementing smooth transitions between them.
  - Updated :cpp:class:`ipc::TangentialCollision` class to replace ``mu`` with separate ``mu_s`` (static friction coefficient) and ``mu_k`` (kinetic friction coefficient). This change applies to the class definition and all related methods.
  - New :cpp:func:`ipc::smooth_mu` functions: Added functions to compute smooth transitions between static and kinetic friction coefficients, including derivatives and related mathematical formulations. These functions improve the modeling of friction forces at varying tangential velocities.
  - Integration with adhesion module: Incorporated smooth friction coefficient calculations into the adhesion module.
  - Tutorial added in `#178 <https://github.com/ipc-sim/ipc-toolkit/pull/178>`_

Python Specific
~~~~~~~~~~~~~~~

- Add faster ``can_collide`` functions to Python in `#135 <https://github.com/ipc-sim/ipc-toolkit/pull/135>`_
- Add ``PyBroadPhase`` and ``PyNarrowPhaseCCD`` classes to wrap the :py:class:`ipctk.BroadPhase` and :py:class:`ipctk.NarrowPhaseCCD` classes, respectively, allowing for custom implementations of these classes in Python.
- Add new constructors to candidate classes (:py:class:`ipctk.EdgeEdgeCandidate`, :py:class:`ipctk.EdgeFaceCandidate`, :py:class:`ipctk.EdgeVertexCandidate`, :py:class:`ipctk.FaceFaceCandidate`, :py:class:`ipctk.FaceVertexCandidate`, :py:class:`ipctk.VertexVertexCandidate`) that accept tuples for easier initialization.
- Include a call to ``std::atexit`` to reset the thread limiter upon program exit to ensure proper cleanup.
- |:warning:| Python :py:class:`ipctk.NarrowPhaseCCD` implementations will not work with multi-threading because of GIL locking.
- Switch from ``py::arg`` to ``_a`` literals in `#168 <https://github.com/ipc-sim/ipc-toolkit/pull/168>`_

Miscellaneous
~~~~~~~~~~~~~

- Add ``/Wall`` and ``/MP`` compiler flags for MSVC in `#134 <https://github.com/ipc-sim/ipc-toolkit/pull/134>`_
- Enable CUDA by default if CUDA is detected by CMake in `#134 <https://github.com/ipc-sim/ipc-toolkit/pull/134>`_
- Devcontainer by `@antoinebou12 <https://github.com/antoinebou12>`_ in `#136 <https://github.com/ipc-sim/ipc-toolkit/pull/136>`_
- Update dependencies for CMake 4.0 in `#158 <https://github.com/ipc-sim/ipc-toolkit/pull/158>`_
- Organize folder structure for generated Xcode project in `#159 <https://github.com/ipc-sim/ipc-toolkit/pull/159>`_

  - Refactor CMake configurations and improve project structure
  - Updated CMake recipes for third-party libraries to set appropriate folder properties for IDE organization.
  - Changed the CPMAddPackage references for scalable-ccd to a more recent commit.
  - Enhanced logging functionality by adding a new ``log_and_throw_error`` function to improve error handling.
  - Improved documentation in the style guide for naming conventions.
  - Move generated ``config.hpp`` file from ``src/ipc`` to ``build/include/src/ipc``
  - Update CUDA builds in ``CMakePresets.json``
  - Remove ``virtual`` tag from :cpp:func:`ipc::BroadPhase::detect_collision_candidates`

- Index typedef in `#161 <https://github.com/ipc-sim/ipc-toolkit/pull/161>`_

  - Add a ``index_t`` typedef for vertex/edge/face ids. Changes default from ``long`` to ``int32_t``.

- Update Tight Inclusion package version to 1.0.6 in `#165 <https://github.com/ipc-sim/ipc-toolkit/pull/165>`_
- Fix cmake for non-top-level inclusion by `@sin3point14 <https://github.com/sin3point14>`_ in `#167 <https://github.com/ipc-sim/ipc-toolkit/pull/167>`_
- Improve and clean up documentation:

  - Fix Error in Docs in `#169 <https://github.com/ipc-sim/ipc-toolkit/pull/169>`_
  - Update docs in `#173 <https://github.com/ipc-sim/ipc-toolkit/pull/173>`_
  - Update docs.yml in `#174 <https://github.com/ipc-sim/ipc-toolkit/pull/174>`_
  - Refactor and clean-up C++ API docs in `#175 <https://github.com/ipc-sim/ipc-toolkit/pull/175>`_


v1.3.1 (Nov 08, 2024)
---------------------

-  Move test data to an external repository in `#113 <https://github.com/ipc-sim/ipc-toolkit/pull/113>`__

   -  Download test data at compile time as needed using CMake

-  Individual convergent formulation flags in `#120 <https://github.com/ipc-sim/ipc-toolkit/pull/120>`__

   -  Replace the ``use_convergent_formulation`` flag in ``Collisions`` with two flags: ``use_area_weighting`` and ``use_improved_max_approximator``.
   -  Move the physical barrier rescaling from collision weights into the ``BarrierPotential`` using a flag ``use_physcial_barrier``.

-  Replace scalar ``tbb::enumerable_thread_specific`` with ``tbb::parallel_reduce`` in `#121 <https://github.com/ipc-sim/ipc-toolkit/pull/121>`__
-  Fix missing ``max_iterations`` and ``tolerance`` variables in ``compute_collision_free_stepsize`` when using ``SWEEP_AND_TINIEST_QUEUE`` by `@antoinebou12 <https://github.com/antoinebou12>`__ in `#123 <https://github.com/ipc-sim/ipc-toolkit/pull/123>`__
-  Add ``cuda.yml`` to test if the code compile with CUDA enabled in `#125 <https://github.com/ipc-sim/ipc-toolkit/pull/125>`__
-  Update filib to allow shared library build in `#122 <https://github.com/ipc-sim/ipc-toolkit/pull/122>`__
-  Fix ``friction_collisions.build`` tutorial (Issue `#126 <https://github.com/ipc-sim/ipc-toolkit/pull/126>`__) in `#127 <https://github.com/ipc-sim/ipc-toolkit/pull/127>`__
-  Sort includes using clang-format in `#129 <https://github.com/ipc-sim/ipc-toolkit/pull/129>`__
-  Add frequently asked questions page to the tutorial documentation
-  Fix barrier API documentation
-  On Apple, link Eigen against Accelerate as a BLAS/LAPACK backend

   -  Requires ``brew install lapack`` to install LAPACKE headers

v1.3.0 (Aug 03, 2024)
---------------------

-  Separated the collision set and potential computations. This allows us to more easily add new potentials in the future. This will require updating calls to ``compute_potential_*``. See the `tutorial <https://ipctk.xyz/tutorial/getting_started.html>`__ for details.
-  Add a ``Barrier`` class to enable dynamic selection of barrier function.
-  Add a ``NarrowPhaseCCD`` class to enable dynamic selection of narrow-phase CCD method.

.. _details-4:

Details
~~~~~~~

-  Refactor potentials in `#83 <https://github.com/ipc-sim/ipc-toolkit/pull/83>`__

   -  Replace "constraint" and "contact" names with "collision"
   -  Removed ``compute_potential_*`` from ``Collision`` and ``Collisions``
   -  Add a new class hierarchy ``Potential`` which represents computing the sum of individual potentials per collision

      -  Implement the barrier potential and friction dissipative potential as Potentials: ``BarrierPotential`` and ``FrictionPotential``

   -  Now, ``Collisions`` serve solely as the set of active collisions
   -  Add the distance mollifier to all collisions with a ``is_mollified()`` function

      -  The default mollifier is $m(x) = 1$, and only ``EdgeEdgeCollision`` overrides this

   -  Remove versions of ``compute_distance`` and ``ccd`` from ``CollisionStencil`` which take the full mesh as input

      -  Instead, expose the versions that take the collision stencil's vertex positions directly

-  Polymorphic barrier in `#84 <https://github.com/ipc-sim/ipc-toolkit/pull/84>`__

   -  Make the barrier function an object so it can be changed at runtime
   -  Add a virtual class ``Barrier`` as an interface for generic barriers
   -  Add ``ClampedLogBarrier`` class which implements the smoothly clamped log barrier functions from [Li et al. 2020]
   -  ``barrier_gradient`` and ``barrier_hessian`` renamed to ``barrier_first_derivative`` and ``barrier_second_derivative`` respectively
   -  Co-authored by `@arvigj <https://github.com/arvigj>`__

-  Update compiler warnings in `#88 <https://github.com/ipc-sim/ipc-toolkit/pull/88>`__

   -  Add ``-Werror=enum-conversion`` and ``-Wfloat-conversion``

-  Fix 🐛 hash when not using Abseil in `#90 <https://github.com/ipc-sim/ipc-toolkit/pull/90>`__
-  Clean-up SpatialHash Broad Phase in `#91 <https://github.com/ipc-sim/ipc-toolkit/pull/91>`__

   -  Replace ``IPC_TOOLKIT_WITH_CORRECT_CCD`` with ``IPC_TOOLKIT_WITH_INEXACT_CCD``

      -  Always include Tight Inclusion CCD because it is used by Nonlinear CCD

   -  Add support for face-face collision (not used anywhere but for completeness and future-proof nonlinear face-face)
   -  Add and use generic functions to ``SpatialHash``
   -  Replace ``camelCase`` with ``snake_case`` in ``SpatialHash`` and ``HashGrid``

-  Update Scalable CCD in `#92 <https://github.com/ipc-sim/ipc-toolkit/pull/92>`__

   -  Updated Scalable CCD (i.e., Sweep and Tiniest Queue and CUDA Tight Inclusion CCD) to the `unified repository <https://github.com/Continuous-Collision-Detection/Scalable-CCD>`__ with support for generic collision pairs.
   -  Renamed ``SWEEP_AND_TINIEST_QUEUE`` to ``SWEEP_AND_PRUNE`` to reflect that it is a standard implementation of the sweep and prune algorithm (see, e.g., "Real-Time Collision Detection" [Ericson 2004])
   -  Renamed ``SWEEP_AND_TINIEST_QUEUE_GPU`` to ``SWEEP_AND_TINIEST_QUEUE`` to reflect that it is the only existing implementation of the sweep and tiniest queue algorithm

-  Mark single argument constructors explicit in `#93 <https://github.com/ipc-sim/ipc-toolkit/pull/93>`__

   -  Mark ``BarrierPotential(double)`` and ``FrictionPotential(double)`` as explicit constructors to avoid implicit conversions from double

-  Fix compatibility with the latest Eigen by `@teseoch <https://github.com/teseoch>`__ in `#94 <https://github.com/ipc-sim/ipc-toolkit/pull/94>`__
-  Add clang-format check action in `#96 <https://github.com/ipc-sim/ipc-toolkit/pull/96>`__
-  Add new project PSD option by `@Huangzizhou <https://github.com/Huangzizhou>`__ in `#95 <https://github.com/ipc-sim/ipc-toolkit/pull/95>`__

   -  Instead of clamping the negative eigenvalues to zero, add the option to flips the sign of negative eigenvalues according to `[Chen et al. 2024] <https://github.com/honglin-c/abs-psd>`__

-  Fix 🐛 Python bindings for Numpy 2 in `#100 <https://github.com/ipc-sim/ipc-toolkit/pull/100>`__
-  Make faces an optional parameter to ``CollisionMesh`` in `#105 <https://github.com/ipc-sim/ipc-toolkit/pull/105>`__
-  Fix Python documentation by `@rc <https://github.com/rc>`_  in `#108 <https://github.com/ipc-sim/ipc-toolkit/pull/108>`__
-  Polymorphic CCD in `#110 <https://github.com/ipc-sim/ipc-toolkit/pull/110>`__

   -  Add narrow phase CCD parent class; pass CCD object to choose method
   -  Replace ``tolerance`` and ``max_iterations`` parameters with ``const NarrowPhaseCCD& narrow_phase_ccd`` parameter
   -  ``NarrowPhaseCCD`` is a virtual class containing the CCD methods for point-point, point-edge, edge-edge, and point-triangle CCD
   -  ``NarrowPhaseCCD`` is implemented by ``InexactCCD``, ``TightInclusionCCD``, and ``AdditiveCCD`` classes
   -  **[Breaking]** The optional parameter order to ``is_step_collision_free`` and ``compute_collision_free_stepsize`` is changed from

      .. code:: cpp

         const BroadPhaseMethod broad_phase_method = DEFAULT_BROAD_PHASE_METHOD,
         const double min_distance = 0.0,
         const double tolerance = DEFAULT_CCD_TOLERANCE,
         const long max_iterations = DEFAULT_CCD_MAX_ITERATIONS);

      to

      .. code:: cpp

         const double min_distance = 0.0,
         const BroadPhaseMethod broad_phase_method = DEFAULT_BROAD_PHASE_METHOD,
         const NarrowPhaseCCD& narrow_phase_ccd = DEFAULT_NARROW_PHASE_CCD);

   -  The inexact floating-point CCD can be enabled beside the Tight Inclusion CCD rather than replacing it

v1.2.1 (Jul 12, 2024)
---------------------

Bug fixes |:bug:| :

- Update Pybind11 to support Numpy 2.0. Fixes segmentation fault as described in `#102 <https://github.com/ipc-sim/ipc-toolkit/issues/102>`__.

v1.2.0 (Dec 11, 2023)
---------------------

Various new features |:rocket:| and some bug fixes |:bug:|.

-  Implement the improved max approximator as described in `[Li et al. 2023] <https://arxiv.org/abs/2307.15908>`__
-  Add a port of the Additive CCD method from `[Li et al. 2021] <https://ipc-sim.github.io/C-IPC/>`__
-  Add a generic implementation of the nonlinear CCD (of linear geometry) algorithm from `[Ferguson et al. 2021] <https://ipc-sim.github.io/rigid-ipc/>`__
-  Add missing codimensional collision support (point-point and point-edge)

.. _details-3:

Details
~~~~~~~

* Update website URL to `ipctk.xyz <https://ipctk.xyz>`__ in `#54 <https://github.com/ipc-sim/ipc-toolkit/pull/54>`__
* Simplify tangential basis Jacobian calculation thanks to `@halehOssadat <https://github.com/halehOssadat>`__ and `@jpanetta <https://github.com/jpanetta>`__ in `#56 <https://github.com/ipc-sim/ipc-toolkit/pull/56>`__
* Update ``FindSIMD.cmake`` to now add support for Neon (Arm/Apple Silicon SIMD instruction set) in `#58 <https://github.com/ipc-sim/ipc-toolkit/pull/58>`__

  * Credit: ``FindSIMD.cmake`` from `Project CHRONO <https://github.com/projectchrono/chrono>`__ under `BSD 3-Clause “New” or “Revised” License <https://github.com/projectchrono/chrono/blob/main/LICENSE>`__.

* Improve the max approximator used (i.e., sum over constraints) as described in `[Li et al. 2023] <https://arxiv.org/abs/2307.15908>`__ in `#55 <https://github.com/ipc-sim/ipc-toolkit/pull/55>`__

  * Add a ``dtype`` to EE collisions to keep track of the distance type for mollified constraints
  * Initialize mesh adjacencies by default
  * Use edge length as the area weighting for codimensional edges

* Improve documentation and tutorials in `#61 <https://github.com/ipc-sim/ipc-toolkit/pull/61>`__

  * Add documentation describing the convergent formulation
  * Add documentation describing the constraint offset/minimum distance
  * Add documentation for broad- and narrow-phase CCD
  * Add documentation for High-Order IPC
  * Also, renames ``CollisionConstraint::minimum_distance`` to ``CollisionConstraint::dmin``

* Add a port of the Additive CCD method from `[Li et al. 2021] <https://ipc-sim.github.io/C-IPC/>`__ in `#62 <https://github.com/ipc-sim/ipc-toolkit/pull/62>`__

  * This is a modified version of the `original open-source implementation <https://github.com/ipc-sim/Codim-IPC>`__ which is under the `Appache-2.0 License <https://github.com/ipc-sim/Codim-IPC/blob/main/LICENSE>`__.
  * Modifications: remove broad phase functions, refactor code to use a single implementation of the ``additive_ccd`` algorithm, utilize our distance function rather than porting the Codim-IPC versions, return ``true`` if the initial distance is less than the minimum distance, and add an explicit ``tmax`` parameter rather than relying on the initial value of ``toi``.
  * This is mostly for reference comparison and it is not integrated into the full code. This also includes the ability to pull the sample CCD queries and run them in a unit-test (requires GMP).
  * This adds missing feature mentioned in `#63 <https://github.com/ipc-sim/ipc-toolkit/discussions/63>`__

* Add Codecov to get a report of unit test code coverage in `#64 <https://github.com/ipc-sim/ipc-toolkit/pull/64>`__

  * Add more tests to improve code coverage and fix small bugs in `#65 <https://github.com/ipc-sim/ipc-toolkit/pull/65>`__

* Fix the symmetric matrix assertion in ``project_to_psd`` and ``project_to_pd`` in `#67 <https://github.com/ipc-sim/ipc-toolkit/pull/67>`__
* Handle codim. point-point collisions in `#66 <https://github.com/ipc-sim/ipc-toolkit/pull/66>`__

  * This adds missing feature as discussed in `#63 <https://github.com/ipc-sim/ipc-toolkit/discussions/63>`__

* Add tests of Python bindings using `nose2 <https://docs.nose2.io/en/latest/>`__ in `#69 <https://github.com/ipc-sim/ipc-toolkit/pull/69>`__
* In CCD, check the initial distance when no motion occurs in `#71 <https://github.com/ipc-sim/ipc-toolkit/pull/71>`__
* Add a generic implementation of the nonlinear CCD (of linear geometry) algorithm from `[Ferguson et al. 2021] <https://ipc-sim.github.io/rigid-ipc/>`__ in `#72 <https://github.com/ipc-sim/ipc-toolkit/pull/72>`__

  * Generic nonlinear trajectories are specified through a ``NonlinearTrajectory`` virtual class. By default the maximum distance between the trajectory and a linearized version is computed using interval arithmetic. That is

    .. math::

      \max_{t \in [0, 1]} \Vert p(\mathrm{lerp}(t_0, t_1, t)) - \mathrm{lerp}(p(t_0), p(t_1), t) \Vert_2 \\
      \leq \sup(\Vert p([t_0, t_1]) - \mathrm{lerp}(p(t_0), p(t_1), [0, 1]) \Vert_2)

    where :math:`p` is the point's position over time, :math:`\mathrm{lerp}(a, b, t) := (b - a) t + a` and :math:`\sup([a,b]):=b`. Because this can be an overly conservative approximation, users can override the ``NonlinearTrajectory::max_distance_from_linear`` function to compute the max directly in closed form, if known.
  * We perform interval arithmetic using `filib <https://github.com/zfergus/filib>`__ which has been shown to be “the only library that is correct, consistent, portable, and efficient” `[Tang et al. 2022] <https://cims.nyu.edu/gcl/papers/2022-Intervals.pdf>`__.
  * Add a nonlinear CCD tutorial to the docs in `#78 <https://github.com/ipc-sim/ipc-toolkit/pull/78>`__

* Add additional compiler warnings and resolve them to be warning-free in `#73 <https://github.com/ipc-sim/ipc-toolkit/pull/73>`__
* Add Python bindings for ``igl::predicate::segment_segment_intersect`` in `#74 <https://github.com/ipc-sim/ipc-toolkit/pull/74>`__
* Integrate `SimpleBVH <https://github.com/ipc-sim/SimpleBVH>`__ as a broad-phase method in `#75 <https://github.com/ipc-sim/ipc-toolkit/pull/75>`__
* Fix the shape derivative of mollified edge-edge contact in `#76 <https://github.com/ipc-sim/ipc-toolkit/pull/76>`__

  * Additionally, this makes the shape derivative computation object-oriented.

* Update Python bindings with recent changes and unified comments in `#77 <https://github.com/ipc-sim/ipc-toolkit/pull/77>`__
* Add support for collision between codimensional edges and points in 3D in `#79 <https://github.com/ipc-sim/ipc-toolkit/pull/79>`__

  * Implements missing features discussed in `#63 <https://github.com/ipc-sim/ipc-toolkit/discussions/63>`__.

v1.1.1 (Aug 18, 2023)
---------------------

* Logo by `@zfergus <https://github.com/zfergus>`__ in `#52 <https://github.com/ipc-sim/ipc-toolkit/pull/52>`__
* Fix vertex-vertex :cpp:`==` and :cpp:`<` functions to be order independent

  * This allows vertex-vertex constraints merge correctly

* Update Tight Inclusion CCD

v1.1.0 (Jul 25, 2023)
---------------------

Large refactoring to make the code more object-oriented rather than passing objects to functions. Other changes include the friction potential now being a function of velocity, bug fixes, and a new tutorial.

.. _details-2:

Details
~~~~~~~

* Large Refactor in `#25 <https://github.com/ipc-sim/ipc-toolkit/pull/25>`__

  * :cpp:`construct_collision_candidates(..., candidates)` → :cpp:`candidates.build(...)`
  * :cpp:`is_step_collision_free(candidates, ...)` → :cpp:`candidates.is_step_collision_free(...)`
  * :cpp:`compute_collision_free_stepsize(candidates, ...)` → :cpp:`candidates.compute_collision_free_stepsize(...)`
  * :cpp:`compute_barrier_potential*(constraints, ...)` → :cpp:`constraints.compute_potential*(...)`
  * :cpp:`compute_shape_derivative(constraints, ...)` → :cpp:`constraints.compute_shape_derivative(...)`
  * :cpp:`compute_minimum_distance(constraints, ...)` → :cpp:`constraints.compute_minimum_distance(...)`
  * :cpp:`construct_friction_constraint_set(..., friction_constraints)` → :cpp:`friction_constraints.build(...)`
  * :cpp:`compute_friction_*(..., friction_constraints, ...)` → :cpp:`friction_constraints.compute_*(...)`
  * Generic :cpp:`CollisionStencil` parent class to :cpp:`Candidates`, :cpp:`CollisionConstraints`, and :cpp:`FrictionConstraints`.
  * Renamed :cpp:`Constraints` to :cpp:`CollisionConstraints`
  * Replaced single letter variable names :cpp:`V`, :cpp:`E`, :cpp:`F` with :cpp:`vertices`/:cpp:`positions`, :cpp:`edges`, :cpp:`faces`
  * Renamed ``*_index`` → ``*_id``
  * Replaced :cpp:`inflation_radius = min_distance / 1.99` with :cpp:`inflation_radius = min_distance / 2` and use rounding mode to conservativly inflate AABBs
  * :cpp:`CollisionConstraints::use_convergent_formulation` and :cpp:`are_shape_derivatives_enabled` must now be accessed through getter and setter functions
  * Friction potentials are now functions of velocity. Previously :cpp:`V0` and :cpp:`V1` were passed and :cpp:`U = V1-V0`. This limited the integration scheme to implicit Euler. Upstream this means you need to multiply the potential by :math:`1/(dv/dx)` to get the correct friction force.

    * Change input :math:`\epsilon_vh` to :math:`\epsilon_v` in `#37 <https://github.com/ipc-sim/ipc-toolkit/pull/37>`__ to reflect the fact that friction is defined in terms of velocity instead of displacement now.

* Changed default :cpp:`project_hessian_to_psd` to :cpp:`false` in `#30 <https://github.com/ipc-sim/ipc-toolkit/pull/30>`__
* Update website with a tutorial (`#31 <https://github.com/ipc-sim/ipc-toolkit/pull/31>`__) and version dropdown list (`#34 <https://github.com/ipc-sim/ipc-toolkit/pull/34>`__)
* Switch from templates to using :cpp:`Eigen::Ref` in `#28 <https://github.com/ipc-sim/ipc-toolkit/pull/28>`__
* Speed up the CCD by limiting the maximum minimum distance to :cpp:`1e-4` in `#43 <https://github.com/ipc-sim/ipc-toolkit/pull/43>`__
* Fix the bug pointed out in `#41 <https://github.com/ipc-sim/ipc-toolkit/pull/41>`__ in `#42 <https://github.com/ipc-sim/ipc-toolkit/pull/42>`__. Namely, to get units of distance in the barrier we should divide the original function by :math:`\hat{d}\cdot(\hat{d} + 2d_{\min})^2` when using distance squared. Before it was being divided by :math:`2d_{\min} \hat{d} + \hat{d}^2`.
* Fix build for IPC_TOOLKIT_WITH_CORRECT_CCD=OFF in `#44 <https://github.com/ipc-sim/ipc-toolkit/pull/44>`__
* Switched from FetchContent to CPM in `#48 <https://github.com/ipc-sim/ipc-toolkit/pull/48>`__. This provides better caching between builds. Additionally, made robin-map and Abseil optional dependencies.
* Add the CFL-Inspired Culling of CCD as described in Section 3 of the Technical Supplement to IPC in `#50 <https://github.com/ipc-sim/ipc-toolkit/pull/50>`__

v1.0.0 (Feb 21, 2023)
---------------------

This is the first official release. |:rocket:|

This is a stable release of the toolkit prior to refactoring the code and making updates to the API.

.. _details-1:

Details
~~~~~~~

* Added a minimum distance optional parameter to all CCD functions (:cpp:`const double min_distance = 0.0`) in `#22 <https://github.com/ipc-sim/ipc-toolkit/pull/22>`__. This is placed as the first optional argument which can break calling code if optional parameters were previously used.
* Added :cpp:`CollisionMesh` in `#7 <https://github.com/ipc-sim/ipc-toolkit/pull/7>`__ to wrap up face and edges into a single data structure.

  * Removes Support for ignoring internal vertices. Instead, users should use the CollisionMesh to map from the full mesh to the surface mesh.
  * This also includes a :cpp:`to_full_dof` function that can map the reduced gradient/hessian to the full mesh's DOF.

Pre-v1.0.0
----------

2021-10-05 (`9e2cc2a <https://github.com/ipc-sim/ipc-toolkit/commit/574f7577daa5e0b51bf5baf20998994b8371216e>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Added
^^^^^

* Added implicits source folder to organize point-plane collisions

.. _e2cc2a-1:

2021-09-05 (`9e2cc2a <https://github.com/ipc-sim/ipc-toolkit/commit/9e22cc2a5f7e7ca048a579f2c94d2241782ecf17>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-1:

Added
^^^^^

* Added support for point vs. (static) analytical plane contact

2021-08-21 (`acf2a80 <https://github.com/ipc-sim/ipc-toolkit/commit/acf2a80544ebe27dc5e440602a3a89243e575e8a>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Changed
^^^^^^^

* Changed CMake target name to ``ipc::toolkit``

2021-07-26 (`1479aae <https://github.com/ipc-sim/ipc-toolkit/commit/1479aaea958daaa4e963529493e4169dc7757913>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-1:

Changed
^^^^^^^

* Updated the CMake system to use modern ``FetchContent`` to download externals

2021-07-22 (`e24c76d <https://github.com/ipc-sim/ipc-toolkit/commit/e24c76ddc818fb9efc4d522ef72a581a15abf751>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Fixed
^^^^^

* Updated CCD strategy when using Tight Inclusion to only perform :cpp:`no_zero_toi=true` when there is no minimum distance

2021-07-17 (`a20f7a2 <https://github.com/ipc-sim/ipc-toolkit/commit/a20f7a2dfea5a04c67ef71d0cd523f69391f2f54>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-2:

Added
^^^^^

* Added :cpp:`detect_edge_face_collision_candidates_brute_force` for 3D intersection broad-phase
* Added ability to save an obj of collision candidates
* Added tests for has_intersection (all pass after fixes)

.. _fixed-1:

Fixed
^^^^^

* Fixed possible numerical rounding problems in HashGrid :cpp:`AABB::are_overlapping`
* Fixed HashGrid's function for getting edge-face intersection candidates

2021-07-15 (`7301b42 <https://github.com/ipc-sim/ipc-toolkit/commit/7301b422a9b9a90c76d9e7abf2f9127bf6d0dbd6>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-2:

Fixed
^^^^^

* Use :cpp:`ignore_codimensional_vertices` in the brute force broad-phase method
* Fixed AABB inflation in brute force and SpatialHash methods

2021-07-08 (`86ae4e5 <https://github.com/ipc-sim/ipc-toolkit/commit/86ae4e5f87eb2c65585920ad3ca0bbb3b57702f6>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-2:

Changed
^^^^^^^

* Replaced vertex group ids with more powerful can_collide function. By default everything can collide with everything (same as before)
* Reordered parameters in :cpp:`construct_constraint_set()`, :cpp:`is_collision_free()`, and :cpp:`compute_collision_free_stepsize()`
* :cpp:`update_barrier_stiffness` now requires the :cpp:`constraint_set` rather than building it
* :cpp:`update_barrier_stiffness` dropped dhat parameter

.. _fixed-3:

Fixed
^^^^^

* SpatialHash for 2D

Removed
^^^^^^^

* Verison of :cpp:`initial_barrier_stiffness` that computes the constraint set and barrier gradient because there are a lot of parameters to these functions

2021-07-05 (`4d16954 <https://github.com/ipc-sim/ipc-toolkit/commit/4d16954012570b3a15346b99b5aedea77266fe86>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-3:

Changed
^^^^^^^

* Renamed directory ``src/spatial_hash/`` → ``src/broad_phase/``
* Renamed files ``src/ccd/broad_phase.*`` → ``src/ccd/aabb.*``

2021-07-05 (`b3808e1 <https://github.com/ipc-sim/ipc-toolkit/commit/b3808e15bdbaba9a6efd4b731db3070e85bcc4b7>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-3:

Added
^^^^^

* Select the broad-phase method for CCD and distance constraints

  * Methods: :cpp:`HASH_GRID`, :cpp:`SPATIAL_HASH`, :cpp:`BRUTE_FORCE`

* CCD parameters for Tight Inclusion's tolerance and maximum iterations

.. _changed-4:

Changed
^^^^^^^

* :cpp:`ignore_codimensional_vertices` to :cpp:`false` by default
* CMake option ``TIGHT_INCLUSION_WITH_NO_ZERO_TOI=ON`` as default

2021-06-18 (`aa59aeb <https://github.com/ipc-sim/ipc-toolkit/commit/aa59aeb0634af981a8f1cfbb6d2ff2b76a04d610>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-5:

Changed
^^^^^^^

* :cpp:`construct_friction_constraint_set` now clears the given :cpp:`friction_constraint_set`

2021-05-18 (`245b13b <https://github.com/ipc-sim/ipc-toolkit/commit/245b13bcc5e99ed52850ae865aaa0ad4e71a43a8>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-6:

Changed
^^^^^^^

* Use TightInclusion degenerate edge-edge for point-point and point-edge CCD

2021-05-11 (`5c34dcd <https://github.com/ipc-sim/ipc-toolkit/commit/5c34dcdf226d46ada962204585fa386eb9b67859>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-7:

Changed
^^^^^^^

* :cpp:`char*` exceptions to :cpp:`std::exceptions`

2021-05-06 (`24056cc <https://github.com/ipc-sim/ipc-toolkit/commit/24056ccb2ca0a03bdef8141bc5011c41547f06b5>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-8:

Changed
^^^^^^^

* Gave :cpp:`dhat_epsilon_scale` a default value of :cpp:`1e-9` in :cpp:`update_barrier_stiffness`
* :warning: Changed order of parameters to :cpp:`update_barrier_stiffness`

  * Flipped :cpp:`bbox_diagonal` and :cpp:`dhat_epsilon_scale`

2021-05-06 (`81d65f3 <https://github.com/ipc-sim/ipc-toolkit/commit/81d65f32e479fea32d0acc29c8a7a532fa55518b>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-4:

Fixed
^^^^^

* Bug in output min distance of :cpp:`update_barrier_stiffness`

2021-05-04 (`59ec167 <https://github.com/ipc-sim/ipc-toolkit/commit/59ec167b85eaf56095a2d0333bdd96146d658ebf>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-9:

Changed
^^^^^^^

* Moved eigen_ext functions into ipc namespace
* Renamed max size matrices with ``Max``

  * ``Eigen::VectorX([0-9])`` → ``ipc::VectorMax$1``
  * ``Eigen::MatrixXX([0-9])`` → ``ipc::VectorMax$1``
  * ``Eigen::ArrayMax([0-9])`` → ``ipc::ArrayMax$1``

2021-05-03 (`664d65f <https://github.com/ipc-sim/ipc-toolkit/commit/664d65fd70dbd350b6bfe5f8a311a89ff4fef3bd>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-4:

Added
^^^^^

* Added utility function to check for edge-edge intersection in 2D and edge-triangle intersection in 3D.
* Optionally: use GMP for exact edge-triangle intersection checks

2021-05-03 (`9b4ebfc <https://github.com/ipc-sim/ipc-toolkit/commit/9b4ebfc0f458645cf33eeebf8211607f45ad9cb4>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-5:

Added
^^^^^

* voxel_size_heuristic.cpp which suggests a good voxel size for the :cpp:`SpatialHash` and :cpp:`HashGrid`

.. _changed-10:

Changed
^^^^^^^

* Changed HashGrid voxel size to be the average edge length not considering displacement length. This results in better performance, but can result in large memory usage.

2021-04-29 (`293d0ad <https://github.com/ipc-sim/ipc-toolkit/commit/293d0ad992c01df561e25c286043c9ae9b901ff0>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-6:

Added
^^^^^

* Added TBB parallel loops to the main function (:cpp:`compute_potential`, :cpp:`compute_friction_potential`, :cpp:`compute_collision_free_stepsize`, etc.)
* Added function :cpp:`addVerticesFromEdges` that adds the vertices connected to edges in parallel and avoids duplicates

.. _changed-11:

Changed
^^^^^^^

* Changed the HashGrid to use :cpp:`ArrayMax3` over :cpp:`VectorX3` to simplify the code

.. _fixed-5:

Fixed
^^^^^

* Fixed some parameters that were not by reference

2021-04-21 (`c8a6d5 <https://github.com/ipc-sim/ipc-toolkit/commit/c8a6d56823793e7be5e89238c3793e25bc45ffa0>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-7:

Added
^^^^^

* Added the SpatialHash from the original IPC code base with some modification to get all candidates in parallel

  * Benchmark results indicate this SpatialHash is faster than the HashGrid with multithreading
  * TODO: Improve HashGrid or fully integrate SpatialHash into ipc.hpp

2021-02-11 (`9c7493 <https://github.com/ipc-sim/ipc-toolkit/commit/9c74938fefa691db6b79c73489c8c661638019c6>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-12:

Changed
^^^^^^^

* Switched to the correct (conservative) CCD of :cite:t:`Wang2021TightInclusion`

  * Can select Etienne Vouga's CCD in the CMake (see README.md)

2021-02-01 (`b510253 <https://github.com/ipc-sim/ipc-toolkit/commit/b51025310223b487e7c39858265d8d5c3e8b1e8a>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-8:

Added
^^^^^

* Added minimum seperation distance (thickness) to distance constraints

  * Based on "Codimensional Incremental Potential Contact" :cite:p:`Li2021CIPC`

2021-02-01 (`a395175 <https://github.com/ipc-sim/ipc-toolkit/commit/a3951750ca5f167ab1d546ae1dadd87d0a9e2497>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-9:

Added
^^^^^

* Added 2D friction model based on the 3D formulation.

  * TODO: Test this further

2021-01-12 (`deee6d0 <https://github.com/ipc-sim/ipc-toolkit/commit/deee6d0f9802910c5565f800492f9a995e65cf7e>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-10:

Added
^^^^^

* Added and optional parameter :cpp:`F2E` to :cpp:`construct_constraint_set()`. This is similar to :cpp:`F` (which maps faces to vertices), but maps faces to edges. This is optional, but recommended for better performance. If not provided a simple linear search will be done per face edge!

  * TODO: Add a function to compute this mapping.

.. _deee6d0-1:

2021-01-09 (`deee6d0 <https://github.com/ipc-sim/ipc-toolkit/commit/deee6d0f9802910c5565f800492f9a995e65cf7e>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-13:

Changed
^^^^^^^

* Replaced VectorXd and MatrixXd with static size versions for local gradient and hessians

2020-11-20 (`93143ad <https://github.com/ipc-sim/ipc-toolkit/commit/93143ad9b31030cde7324a83354268021e1cb9da>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-14:

Changed
^^^^^^^

* Removed TBB parallelization form the hash grid because we get better performance without it.

  * TODO: Improve parallelization in the hash grid or switch to the original IPC spatial hash

2020-11-06 (`4553509 <https://github.com/ipc-sim/ipc-toolkit/commit/4553509fe6a4e6b78c041018cd6db3fdf23b4730>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-6:

Fixed
^^^^^

* Fixed multiplicity for point-triangle distance computation to avoid duplicate point-point and point-edge pairs.

2020-10-22 (`51f4903 <https://github.com/ipc-sim/ipc-toolkit/commit/51f49030dbeec15a6a7544826f5531811a779402>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-7:

Fixed
^^^^^

* Projection of the hessian to PSD. This was completely broken as the projected matrix was never used.

2020-10-22 (`9be6c0f <https://github.com/ipc-sim/ipc-toolkit/commit/9be6c0f7e2534e426e3f09f4c547406d50d5cf9c>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-8:

Fixed
^^^^^

* Mollification of EE constraints that have a distance type of PP or PE
* If there is no mollification needed then the PP and PE constraints are stored with multiplicity
* Set the parallel EE friction constraint threshold to eps_x like in IPC

  * This avoid needing the mollification for the normal force and these forces are small anyways

2020-10-10 (`cb8b53f <https://github.com/ipc-sim/ipc-toolkit/commit/cb8b53fb098598ba5e8c95d4bdb4730e8df9382e>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-9:

Fixed
^^^^^

* Assertions in :cpp:`compute_collision_free_stepsize`

2020-10-10 (`4a5f84f <https://github.com/ipc-sim/ipc-toolkit/commit/4a5f84f1177bdae1a265dc15a84603bbc389936d>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-10:

Fixed
^^^^^

* Point-triangle distance type by replacing it with the one used in the original IPC code

2020-10-10 (`1d51a61 <https://github.com/ipc-sim/ipc-toolkit/commit/1d51a61d60bb25e08c9937285ff9e44459a2223f>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-11:

Added
^^^^^

* Boolean parameter in :cpp:`compute_friction_potential_hessian` that controls if the hessian is projected to PSD

2020-10-09 (`b737fb0 <https://github.com/ipc-sim/ipc-toolkit/commit/b737fb0e708eac5a7775766f162a5d2067db2fa4>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-12:

Added
^^^^^

* Parameter for vertex group IDs to exclude some collisions (e.g., self collisions)

2020-10-08 (`6ee60ae <https://github.com/ipc-sim/ipc-toolkit/commit/6ee60aeaef6d7f88013ee2ee3d544e7403282527>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-13:

Added
^^^^^

* Second version of :cpp:`update_barrier_stiffness()` that takes an already computed minimum distance and world bounding box diagonal

2020-10-08 (`cc3947d <https://github.com/ipc-sim/ipc-toolkit/commit/cc3947d48bc069488f6a773424e30fe67eb4b5f1>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-14:

Added
^^^^^

* Second version of :cpp:`initial_barrier_stiffness()` that takes an already computed barrier gradient
* Assertions on :cpp:`initial_barrier_stiffness()` input

  * :cpp:`average_mass > 0 && min_barrier_stiffness_scale > 0`

.. _changed-15:

Changed
^^^^^^^

* Fixed typo in :cpp:`initial_barrier_stiffness()` name (was :cpp:`intial_barrier_stiffness()`)

.. _section-1:

2020-10-07 (`5582582 <https://github.com/ipc-sim/ipc-toolkit/commit/5582582bc2f54464bfcee4ba0ec2b7e6975f596f>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-15:

Added
^^^^^

* :cpp:`FrictionConstraint` structures to store friction information (i.e., tangent basis, normal force magnitude, closest points, and coefficient of friction)
* Unit test that compares the original IPC code's friction components with the toolkit's

.. _changed-16:

Changed
^^^^^^^

* :cpp:`compute_friction_bases()` is now :cpp:`construct_friction_constraint_set()`

  * It now takes the coefficient of friction (:cpp:`mu`)
  * It now puts all information inside of the :cpp:`FrictionConstraints` (:cpp:`friction_constraint_set`)

2020-10-06 (`b48ba0e <https://github.com/ipc-sim/ipc-toolkit/commit/b48ba0ec9d60754e7670e28fd1987b0c78cd809f>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-17:

Changed
^^^^^^^

* During :cpp:`construct_constraint_set()` the constraints are added based on distance type

  * Duplicate vertex-vertex and edge-vertex constraints are handled by a multiplicity multiplier
  * Edge-edge constraints are always line-line distances
  * Point-triangle constraints are always point-plane distances

2020-10-05 (`9a4576b <https://github.com/ipc-sim/ipc-toolkit/commit/9a4576b209302c79296593ac213ed8ce85510f3b>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _fixed-11:

Fixed
^^^^^

* Fixed a bug in the point-triangle closest points and tangent basis computed in :cpp:`compute_friction_bases()`
* Fixed a bug in :cpp:`edge_edge_tangent_basis()` used to compute the tangent basis for friction

2020-09-19 (`31a37e0 <https://github.com/ipc-sim/ipc-toolkit/commit/31a37e04abc9ecec325e00be97fd42b89c895b45>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-16:

Added
^^^^^

* spdlog for logging information

2020-09-19 (`acb7664 <https://github.com/ipc-sim/ipc-toolkit/commit/acb7664792982685f6de28468ba126f5e531834f>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _changed-18:

Changed
^^^^^^^

* Headers are now include with the prefix ``ipc/``

  * E.g., :cpp:`#include <ipc.hpp>` → :cpp:`#include <ipc/ipc.hpp>`

2020-09-04 (`7dd2ab7 <https://github.com/ipc-sim/ipc-toolkit/commit/7dd2ab7a255ffd23ccdfe5aee08bca6a142f75a7>`__)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. _added-17:

Added
^^^^^

* Collision constraint to store distance constraint pairs

  * :cpp:`EdgeEdgeConstraint` stores the edge-edge mollifier threshold (:cpp:`eps_x`)

.. _changed-19:

Changed
^^^^^^^

* Input parameter :cpp:`dhat_squared` is now :cpp:`dhat` (i.e., non-squared value)
* Input parameter :cpp:`epsv_times_h_squared` is now :cpp:`epsv_times_h` (i.e., non-squared value)
* :cpp:`Constraints` replaced :cpp:`Candidates`
* :cpp:`construct_constraint_set()` now takes the rest vertex position (:cpp:`V_rest`)
* :cpp:`compute_barrier_potential*()` no longer take the rest vertex position
