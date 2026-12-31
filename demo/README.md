# IPC Toolkit Demo

A small rigid and affine body dynamics simulator built from IPC Toolkit
components. We use it to test the library and to show how to integrate it. It is
**not** part of the library.

It supports:

- Rigid bodies and affine bodies, in 2D and 3D
- Frictional contact
- Static and kinematic bodies
- Joints (affine bodies only)

## Building

For Python, install the package from the root of the repository. This builds the
demo as the `ipctk.demo` submodule:

```sh
pip install ".[demo]"
ipctk-rigid scene.glb            # view and simulate a glTF scene
python python/examples/joints.py # double pendulum
```

For C++, turn on `IPC_TOOLKIT_BUILD_DEMO` (it is off by default) and link to
`ipc::toolkit::demo`.

## Example

Drop a cube onto the ground, given a cube mesh with vertices `V`, edges `E`, and
faces `F`:

```cpp
#include <ipc/dynamics/rigid/rigid_bodies.hpp>
#include <simulator.hpp>

using namespace ipc;

// Hold the cube above the ground.
std::vector<rigid::Pose> poses = { rigid::Pose(
    Eigen::Vector3d(0, 1, 0), Eigen::Vector3d::Zero()) };

auto bodies = rigid::RigidBodies::build_from_meshes(
    { V }, { E }, { F }, /*densities=*/{ 1000.0 }, poses);

// The ground is the plane y = 0.
bodies->planes.emplace_back(
    Eigen::Vector3d::UnitY(), Eigen::Vector3d::Zero());

demo::Simulator sim(bodies, poses, /*dt=*/0.01);
sim.run(/*t_end=*/0.6);

const std::vector<rigid::Pose> final_poses = sim.rigid_poses();
```

The same in Python:

```python
import numpy as np
import ipctk

poses = ipctk.Poses([ipctk.Pose(np.array([0.0, 1.0, 0.0]), np.zeros(3))])

bodies = ipctk.RigidBodies(
    rest_positions=[V],
    edges=[E],
    faces=[F],
    densities=[1000.0],
    initial_poses=poses,
)
# `planes` returns a copy, so we assign the whole list.
bodies.planes = [ipctk.Hyperplane(np.array([0.0, 1.0, 0.0]), np.zeros(3))]

sim = ipctk.demo.Simulator(bodies, poses, dt=0.01)
sim.run(0.6)

final_poses = sim.rigid_poses
```

## Source layout

| File | Contents |
|------|----------|
| `src/simulator.{hpp,cpp}` | The time-stepping loop, settings, and the problem we give to [PolySolve](https://github.com/polyfem/polysolve) |
| `src/dof_mapping.{hpp,cpp}` | How rigid and affine DOFs map to world vertices, with their collision detection |
| `src/kinematic_driver.{hpp,cpp}` | Target poses for kinematic bodies |
| `python/simulator.cpp` | The `ipctk.demo` Python bindings |

The demo's tests are in `tests/src/tests/demo/`.

## Learn more

- [Rigid and Affine Body Dynamics](../docs/source/tutorials/rigid_affine_dynamics.rst):
  how to use the simulator
