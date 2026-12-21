#include <ipc/config.hpp>

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <tests/utils.hpp>

#include <ipc/broad_phase/cuda/lbvh.hpp>
#include <ipc/broad_phase/lbvh.hpp>
#include <ipc/ccd/additive_ccd.hpp>
#include <ipc/ccd/cuda/additive_ccd_stepsize.hpp>
#include <ipc/ipc.hpp>
#include <ipc/utils/cuda/is_available.hpp>

#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <string>

using namespace ipc;

TEST_CASE("Benchmark GPU stepsize", "[!benchmark][ccd][gpu]")
{
    if (!cuda::is_available()) {
        SKIP("No CUDA device available");
    }

    // The step between the two frames, and a hundredth of it. The shorter step
    // collides late or not at all, so the running minimum prunes little and the
    // broad phase does most of the work.
    const double step_scale = GENERATE(1.0, 0.01);

    std::string mesh_name_t0, mesh_name_t1;
    SECTION("Cloth-Funnel")
    {
        mesh_name_t0 = "cloth-funnel/227.ply";
        mesh_name_t1 = "cloth-funnel/228.ply";
    }
    SECTION("Armadillo-Rollers")
    {
        mesh_name_t0 = "armadillo-rollers/326.ply";
        mesh_name_t1 = "armadillo-rollers/327.ply";
    }
    SECTION("Rod-Twist")
    {
        mesh_name_t0 = "rod-twist/3036.ply";
        mesh_name_t1 = "rod-twist/3037.ply";
    }
    SECTION("Cloth-Ball")
    {
        mesh_name_t0 = "cloth_ball92.ply";
        mesh_name_t1 = "cloth_ball93.ply";
    }
    SECTION("N-Body-Simulation")
    {
        mesh_name_t0 = "n-body-simulation/balls16_18.ply";
        mesh_name_t1 = "n-body-simulation/balls16_19.ply";
    }
    SECTION("Puffer-Ball")
    {
        mesh_name_t0 = "puffer-ball/20.ply";
        mesh_name_t1 = "puffer-ball/21.ply";
    }
    CAPTURE(mesh_name_t0, step_scale);

    Eigen::MatrixXd V0, V1;
    Eigen::MatrixXi E, F;
    if (!tests::load_mesh(mesh_name_t0, V0, E, F)
        || !tests::load_mesh(mesh_name_t1, V1, E, F)) {
        SKIP("Unable to load " << mesh_name_t0 << " and/or " << mesh_name_t1);
    }

    const CollisionMesh mesh = CollisionMesh::build_from_full_mesh(V0, E, F);
    // Discard codimensional/internal vertices
    V0 = mesh.vertices(V0);
    V1 = V0 + step_scale * (mesh.vertices(V1) - V0);

    const AdditiveCCD ccd;
    LBVH cpu_broad_phase;
    cuda::LBVH gpu_broad_phase;
    cuda::AdditiveCCDStepsizeOptions float_options;
    float_options.precision =
        cuda::AdditiveCCDStepsizeOptions::Precision::FLOAT;

    BENCHMARK("CPU")
    {
        return compute_collision_free_stepsize(
            mesh, V0, V1, std::nullopt, &cpu_broad_phase, ccd);
    };

    BENCHMARK("GPU, double")
    {
        // Through the generic entry point, which dispatches to the GPU.
        return ipc::compute_collision_free_stepsize(
            mesh, V0, V1, std::nullopt, &gpu_broad_phase, ccd);
    };

    BENCHMARK("GPU, float")
    {
        return cuda::compute_collision_free_stepsize(
            mesh, V0, V1, std::nullopt, &gpu_broad_phase, ccd, float_options);
    };
}

#endif
