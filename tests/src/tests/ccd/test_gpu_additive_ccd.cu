// Runs the additive CCD queries in a CUDA kernel and checks them against
// ipc::AdditiveCCD on the host, which calls the same detail functions after
// handling its query mode.

#include <ipc/config.hpp>

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <ipc/ccd/additive_ccd.hpp>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <tests/gpu_utils.hpp>

#include <array>
#include <random>
#include <vector>

// Only ipc::tests: with `using namespace ipc`, nvcc's generated stub cannot
// tell this file's anonymous namespace from those in ipc's headers.
using namespace ipc::tests;

namespace {

// Each query is its kind (0: point-triangle, 1: edge-edge) and eight points:
// four at t = 0, then the same four at t = 1.
constexpr int QUERY_SIZE = 1 + 8 * 3;
// The input starts with the query count and the CCD's parameters.
constexpr int HEADER_SIZE = 4;

__global__ void additive_ccd_kernel(const double* in, double* out)
{
    if (blockIdx.x != 0 || threadIdx.x != 0) {
        return;
    }
    const int n = static_cast<int>(in[0]);
    const double min_distance = in[1];
    const double rescaling = in[2];
    const long max_iterations = static_cast<long>(in[3]);

    for (int i = 0; i < n; ++i) {
        const double* q = in + HEADER_SIZE + QUERY_SIZE * i;
        const auto v = [&](const int k) {
            return Eigen::Vector3d(q[1 + 3 * k], q[2 + 3 * k], q[3 + 3 * k]);
        };
        double toi = -1;
        const bool hit = q[0] == 0
            ? ipc::detail::additive_point_triangle_ccd<double>(
                  v(0), v(1), v(2), v(3), v(4), v(5), v(6), v(7), toi,
                  min_distance, 1.0, rescaling, max_iterations)
            : ipc::detail::additive_edge_edge_ccd<double>(
                  v(0), v(1), v(2), v(3), v(4), v(5), v(6), v(7), toi,
                  min_distance, 1.0, rescaling, max_iterations);
        out[2 * i] = hit ? 1 : 0;
        out[2 * i + 1] = toi;
    }
}

struct Query {
    int kind; // 0: point-triangle, 1: edge-edge
    std::array<Eigen::Vector3d, 8> v;
};

std::vector<Query> make_queries()
{
    std::vector<Query> queries;
    const auto add = [&](int kind, std::array<Eigen::Vector3d, 4> t0,
                         std::array<Eigen::Vector3d, 4> t1) {
        Query q { kind, {} };
        for (int k = 0; k < 4; ++k) {
            q.v[k] = t0[k];
            q.v[4 + k] = t1[k];
        }
        queries.push_back(q);
    };
    using V = Eigen::Vector3d;

    // A triangle in the z = 0 plane, and edges along x and y.
    const V a(-1, 0, -1), b(1, 0, -1), c(0, 0, 1);
    // Point-triangle: a hit, one ending exactly on the plane, a miss beside
    // the triangle, a point that does not move, and one touching at t = 0.
    add(0, { V(0, 1, 0), a, b, c }, { V(0, -1, 0), a, b, c });
    add(0, { V(0, 1, 0), a, b, c }, { V(0, 0, 0), a, b, c });
    add(0, { V(3, 1, 0), a, b, c }, { V(3, -1, 0), a, b, c });
    add(0, { V(0, 1, 0), a, b, c }, { V(0, 1, 0), a, b, c });
    add(0, { V(0, 0, 0), a, b, c }, { V(0, -1, 0), a, b, c });
    // Edge-edge: crossing edges, parallel edges closing, parallel edges far
    // apart, a miss, and edges touching at t = 0.
    add(1, { V(-1, 1, 0), V(1, 1, 0), V(0, 0, -1), V(0, 0, 1) },
        { V(-1, -1, 0), V(1, -1, 0), V(0, 0, -1), V(0, 0, 1) });
    add(1, { V(-1, 1, 0), V(1, 1, 0), V(-1, 0, 0), V(1, 0, 0) },
        { V(-1, -1, 0), V(1, -1, 0), V(-1, 0, 0), V(1, 0, 0) });
    add(1, { V(-1, 10, 0), V(1, 10, 0), V(-1, 0, 0), V(1, 0, 0) },
        { V(-1, 9, 0), V(1, 9, 0), V(-1, 0, 0), V(1, 0, 0) });
    add(1, { V(3, 1, 0), V(5, 1, 0), V(0, 0, -1), V(0, 0, 1) },
        { V(3, -1, 0), V(5, -1, 0), V(0, 0, -1), V(0, 0, 1) });
    add(1, { V(-1, 0, 0), V(1, 0, 0), V(0, 0, -1), V(0, 0, 1) },
        { V(-1, -1, 0), V(1, -1, 0), V(0, 0, -1), V(0, 0, 1) });

    // Random primitives moving by up to their own size, so many collide.
    std::mt19937 gen(321);
    std::uniform_real_distribution<double> u(-1, 1);
    const auto random_point = [&]() { return V(u(gen), u(gen), u(gen)); };
    for (int i = 0; i < 400; ++i) {
        std::array<V, 4> t0, t1;
        for (int k = 0; k < 4; ++k) {
            t0[k] = random_point();
            t1[k] = t0[k] + random_point();
        }
        add(i % 2, t0, t1);
    }
    return queries;
}

} // namespace

TEST_CASE("GPU additive CCD matches the host", "[ccd][additive][cuda][gpu]")
{
    skip_if_no_cuda_device();

    struct Config {
        double min_distance, rescaling;
        long max_iterations;
    };
    const Config config = GENERATE(
        Config { 0.0, 0.99, 10'000 }, // CloIPC's
        Config { 0.0, ipc::AdditiveCCD::DEFAULT_CONSERVATIVE_RESCALING,
                 ipc::AdditiveCCD::UNLIMITTED_ITERATIONS }, // the default
        Config { 1e-3, ipc::AdditiveCCD::DEFAULT_CONSERVATIVE_RESCALING,
                 10'000 });
    CAPTURE(config.min_distance, config.rescaling, config.max_iterations);

    const std::vector<Query> queries = make_queries();
    std::vector<double> in = { double(queries.size()), config.min_distance,
                               config.rescaling,
                               double(config.max_iterations) };
    for (const Query& q : queries) {
        in.push_back(q.kind);
        for (const Eigen::Vector3d& v : q.v) {
            in.insert(in.end(), v.data(), v.data() + 3);
        }
    }

    const std::vector<double> out =
        run_gpu_kernel(additive_ccd_kernel, in, 2 * queries.size());

    const ipc::AdditiveCCD ccd(config.max_iterations, config.rescaling);
    int hits = 0;
    for (size_t i = 0; i < queries.size(); ++i) {
        CAPTURE(i);
        const auto& v = queries[i].v;
        double toi = -1;
        const bool hit = queries[i].kind == 0
            ? ccd.point_triangle_ccd(
                  v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], toi,
                  config.min_distance)
            : ccd.edge_edge_ccd(
                  v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], toi,
                  config.min_distance);
        CHECK((out[2 * i] != 0) == hit);
        if (hit) {
            ++hits;
            // The same arithmetic, up to how each compiler fuses multiplies
            // and adds.
            CHECK(out[2 * i + 1] == Catch::Approx(toi).epsilon(1e-9));
        }
    }
    // The batch must exercise both outcomes.
    CHECK(hits > 10);
    CHECK(hits < int(queries.size()));
}

#endif // IPC_TOOLKIT_WITH_CUDA
