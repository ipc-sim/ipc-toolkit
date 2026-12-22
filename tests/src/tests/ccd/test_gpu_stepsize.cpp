#include <ipc/config.hpp>

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <tests/utils.hpp>

#include <ipc/broad_phase/cuda/lbvh.hpp>
#include <ipc/broad_phase/lbvh.hpp>
#include <ipc/ccd/additive_ccd.hpp>
#include <ipc/ccd/cuda/additive_ccd_stepsize.hpp>
#include <ipc/ipc.hpp>
#include <ipc/utils/cuda/is_available.hpp>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>

#include <string>
#include <utility>
#include <vector>

using namespace ipc;

namespace {

struct Scene {
    CollisionMesh mesh;
    Eigen::MatrixXd V0, V1;
};

// A test-data step, shortened by step_scale.
std::optional<Scene> load_scene(
    const std::string& t0, const std::string& t1, const double step_scale)
{
    Eigen::MatrixXd V0, V1;
    Eigen::MatrixXi E, F;
    if (!tests::load_mesh(t0, V0, E, F) || !tests::load_mesh(t1, V1, E, F)) {
        return std::nullopt;
    }
    Scene s { CollisionMesh::build_from_full_mesh(V0, E, F), {}, {} };
    s.V0 = s.mesh.vertices(V0);
    s.V1 = s.V0 + step_scale * (s.mesh.vertices(V1) - s.V0);
    return s;
}

double cpu_stepsize(const Scene& s, const AdditiveCCD& ccd)
{
    LBVH lbvh;
    return compute_collision_free_stepsize(
        s.mesh, s.V0, s.V1, std::nullopt, &lbvh, ccd);
}

} // namespace

TEST_CASE(
    "The GPU stepsize matches the CPU stepsize", "[ccd][additive][gpu][cuda]")
{
    if (!cuda::is_available()) {
        SKIP("No CUDA device available");
    }

    using ScenePair = std::pair<std::string, std::string>;
    const std::vector<ScenePair> scenes = tests::is_simulated_gpu()
        ? std::vector<ScenePair> { { "two-cubes-far.ply",
                                     "two-cubes-intersecting.ply" },
                                   { "thick-cloth/t0.ply",
                                     "thick-cloth/t1.ply" } }
        : std::vector<ScenePair> { { "cloth_ball92.ply", "cloth_ball93.ply" },
                                   { "cloth-funnel/227.ply",
                                     "cloth-funnel/228.ply" } };
    const auto [t0, t1] = GENERATE_COPY(from_range(scenes));
    // The full step collides early; a hundredth of it collides late or not
    // at all, so the running minimum prunes little. The simulator's small
    // scenes have nothing left to settle at a hundredth of the step, so they
    // only run the full step.
    const std::vector<double> step_scales = tests::is_simulated_gpu()
        ? std::vector<double> { 1.0 }
        : std::vector<double> { 1.0, 0.01 };
    const double step_scale = GENERATE_COPY(from_range(step_scales));
    CAPTURE(t0, step_scale);
    const std::optional<Scene> s = load_scene(t0, t1, step_scale);
    if (!s) {
        SKIP("Scene not available");
    }

    const AdditiveCCD ccd;
    const double expected = cpu_stepsize(*s, ccd);
    // nvcc fuses multiply-adds on the device, so double results match the CPU
    // only up to rounding accumulated over the additive iterations.
    const auto double_match = Catch::Approx(expected).epsilon(1e-9);

    cuda::LBVH lbvh;
    cuda::AdditiveCCDStepsizeOptions options;
    cuda::AdditiveCCDStepsizeStats stats;

    SECTION("Double, with the default cap")
    {
        const double toi = cuda::compute_collision_free_stepsize(
            s->mesh, s->V0, s->V1, std::nullopt, &lbvh, ccd, options, &stats);
        CHECK(stats.on_device);
        CHECK(toi == double_match);
    }

    SECTION("Double, with every query finished on the CPU")
    {
        options.iteration_cap = 1;
        const double toi = cuda::compute_collision_free_stepsize(
            s->mesh, s->V0, s->V1, std::nullopt, &lbvh, ccd, options, &stats);
        CHECK(stats.on_device);
        CHECK(stats.num_unsettled > 0);
        CHECK(toi == double_match);
    }

    SECTION("Double, with every query finished on the device")
    {
        options.iteration_cap = -1;
        const double toi = cuda::compute_collision_free_stepsize(
            s->mesh, s->V0, s->V1, std::nullopt, &lbvh, ccd, options, &stats);
        CHECK(stats.on_device);
        CHECK(stats.num_unsettled == 0);
        CHECK(toi == double_match);
    }

    SECTION("Float")
    {
        options.precision = cuda::AdditiveCCDStepsizeOptions::Precision::FLOAT;
        const double toi = cuda::compute_collision_free_stepsize(
            s->mesh, s->V0, s->V1, std::nullopt, &lbvh, ccd, options, &stats);
        CHECK(stats.on_device);
        CHECK(toi == Catch::Approx(expected).epsilon(5e-2).margin(1e-12));
    }

    SECTION("Through ipc::compute_collision_free_stepsize")
    {
        // Qualified, or argument-dependent lookup would pick the
        // ipc::cuda overload for a cuda::LBVH and skip the dispatch.
        const double toi = ipc::compute_collision_free_stepsize(
            s->mesh, s->V0, s->V1, std::nullopt, &lbvh, ccd);
        CHECK(toi == double_match);
    }
}

TEST_CASE(
    "The GPU stepsize falls back to the CPU for meshes with thickness",
    "[ccd][additive][gpu][cuda]")
{
    if (!cuda::is_available()) {
        SKIP("No CUDA device available");
    }

    // A triangle at z = 0, and one above it falling through.
    Eigen::MatrixXd V0(6, 3);
    V0 << -1, -1, 0, 1, -1, 0, 0, 1, 0, -1, -1, 1, 1, -1, 1, 0, 1, 1;
    Eigen::MatrixXd V1 = V0;
    V1.bottomRows(3).col(2).setConstant(-1);
    Eigen::MatrixXi F(2, 3), E(6, 2);
    F << 0, 1, 2, 3, 4, 5;
    E << 0, 1, 1, 2, 2, 0, 3, 4, 4, 5, 5, 3;
    Scene s { CollisionMesh(V0, E, F), V0, V1 };
    s.mesh.set_face_thickness(Eigen::Vector2d::Constant(0.1));

    const AdditiveCCD ccd;
    cuda::LBVH lbvh;
    cuda::AdditiveCCDStepsizeStats stats;
    const double toi = cuda::compute_collision_free_stepsize(
        s.mesh, s.V0, s.V1, std::nullopt, &lbvh, ccd, {}, &stats);
    CHECK_FALSE(stats.on_device);
    CHECK(toi == Catch::Approx(cpu_stepsize(s, ccd)));
    CHECK(toi < 0.45); // stops short of the 0.2 gap the thickness keeps
}

#endif
