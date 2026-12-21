#include "additive_ccd_stepsize.hpp"

#include <ipc/broad_phase/cuda/lbvh.hpp>
#include <ipc/candidates/candidates.hpp>
#include <ipc/candidates/min_distance.hpp>
#include <ipc/utils/cuda/device_buffer.cuh>
#include <ipc/utils/cuda/device_utils.cuh>
#include <ipc/utils/profiler.hpp>

#include <cassert>
#include <memory>
#include <type_traits>

namespace ipc::cuda {

namespace {

    using Pair = LBVH::CandidatePair;

    /// @brief A query the device did not settle, with a lower bound on its time of impact.
    struct Unsettled {
        Pair pair;
        double lower_bound;
    };

    enum class Kind : uint8_t { FACE_VERTEX, EDGE_EDGE };

    // Times are in [0, 1], and the bits of a non-negative double order like the
    // numbers, so an integer atomicMin on the bits keeps the earliest time.
    constexpr unsigned long long ONE_BITS = 0x3FF0000000000000ULL;

    __device__ inline double to_time(const unsigned long long bits)
    {
        return __longlong_as_double(static_cast<long long>(bits));
    }

    __device__ inline unsigned long long to_bits(const double t)
    {
        return static_cast<unsigned long long>(__double_as_longlong(t));
    }

    __device__ inline Eigen::Vector3d load(const double* V, const int v)
    {
        return Eigen::Vector3d(V[3 * v], V[3 * v + 1], V[3 * v + 2]);
    }

    __device__ inline void push_unsettled(
        Unsettled* out,
        unsigned int* count,
        const unsigned int capacity,
        const Pair pair,
        const double lower_bound)
    {
        const unsigned int k = atomicAdd(count, 1u);
        if (k < capacity) { // The host retries with room for all of them.
            out[k] = { pair, lower_bound };
        }
    }

    /// @brief Run every candidate of one kind, lowering the earliest time and recording the queries left unsettled.
    template <typename T, Kind KIND>
    __global__ void additive_pass(
        const double* V0,
        const double* V1,
        const int* edges,
        const int* faces,
        const Pair* pairs,
        const size_t n,
        const double min_distance,
        const double rescaling,
        const long max_iterations,
        const bool capped,
        unsigned long long* earliest,
        Unsettled* unsettled,
        unsigned int* num_unsettled,
        const unsigned int capacity)
    {
        const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
        if (i >= n) {
            return;
        }
        const Pair pair = pairs[i];

        // The four vertices, as the host candidates list them: a face-vertex
        // pair is (face, vertex), an edge-edge pair is two edges.
        int q[4];
        if constexpr (KIND == Kind::FACE_VERTEX) {
            q[0] = pair.b;
            q[1] = faces[3 * pair.a];
            q[2] = faces[3 * pair.a + 1];
            q[3] = faces[3 * pair.a + 2];
        } else {
            q[0] = edges[2 * pair.a];
            q[1] = edges[2 * pair.a + 1];
            q[2] = edges[2 * pair.b];
            q[3] = edges[2 * pair.b + 1];
        }
        Eigen::Vector3d points[8];
        for (int k = 0; k < 4; ++k) {
            points[k] = load(V0, q[k]);
            points[4 + k] = load(V1, q[k]);
        }

        // Skip parallel edges when using floating point. These will be computed
        // on the CPU in double.
        if constexpr (KIND == Kind::EDGE_EDGE && !std::is_same_v<T, double>) {
            if (::ipc::detail::edges_misclassified_as_parallel<T>(points)) {
                push_unsettled(unsettled, num_unsettled, capacity, pair, 0);
                return;
            }
        }

        // A stale read only prunes less.
        const double tmax =
            to_time(*static_cast<volatile const unsigned long long*>(earliest));

        ::ipc::detail::AdditiveCCDWarnings warnings;
        double toi = 0;
        bool hit;
        if constexpr (KIND == Kind::FACE_VERTEX) {
            hit = ::ipc::additive_point_triangle_ccd<T>(
                points[0], points[1], points[2], points[3], points[4],
                points[5], points[6], points[7], toi, min_distance, tmax,
                rescaling, max_iterations, &warnings);
        } else {
            hit = ::ipc::additive_edge_edge_ccd<T>(
                points[0], points[1], points[2], points[3], points[4],
                points[5], points[6], points[7], toi, min_distance, tmax,
                rescaling, max_iterations, &warnings);
        }

        if (capped && warnings.reached_max_iterations) {
            push_unsettled(unsettled, num_unsettled, capacity, pair, toi);
        } else if (hit) {
            atomicMin(earliest, to_bits(toi));
        }
    }

    /// @brief Keep the unsettled queries that could still beat the earliest time.
    __global__ void keep_contenders(
        const Unsettled* unsettled,
        const unsigned int n,
        const unsigned long long* earliest,
        Pair* kept,
        unsigned int* num_kept)
    {
        const unsigned int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) {
            return;
        }
        if (unsettled[i].lower_bound < to_time(*earliest)) {
            kept[atomicAdd(num_kept, 1u)] = unsettled[i].pair;
        }
    }

    double cpu_stepsize(
        const CollisionMesh& mesh,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        const std::optional<double> min_distance,
        LBVH& broad_phase,
        const AdditiveCCD& narrow_phase_ccd)
    {
        Candidates candidates;
        candidates.build(
            mesh, vertices_t0, vertices_t1,
            /*inflation_radius=*/0.5 * min_distance.value_or(0.0),
            &broad_phase);
        return candidates.compute_collision_free_stepsize(
            mesh, vertices_t0, vertices_t1, min_distance, narrow_phase_ccd);
    }

    template <typename T>
    double device_stepsize(
        const CollisionMesh& mesh,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
        Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
        const std::optional<double> min_distance,
        LBVH& broad_phase,
        const AdditiveCCD& narrow_phase_ccd,
        const long iteration_cap,
        AdditiveCCDStepsizeStats& stats)
    {
        broad_phase.build(
            vertices_t0, vertices_t1, mesh.edges(), mesh.faces(),
            /*inflation_radius=*/0.5 * min_distance.value_or(0.0));
        const LBVH::DeviceCandidateView views[2] = {
            broad_phase.detect_face_vertex_candidates_device(),
            broad_phase.detect_edge_edge_candidates_device(),
        };
        stats.num_candidates = views[0].size + views[1].size;
        if (stats.num_candidates == 0) {
            return 1;
        }

        // The narrow phase reads the positions as rows, and the mesh tables.
        const Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor> V0 =
            vertices_t0;
        const Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor> V1 =
            vertices_t1;
        const Eigen::Matrix<
            int, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>
            E = mesh.edges(),
            F = mesh.faces();
        DeviceBuffer<double> d_V0, d_V1;
        DeviceBuffer<int> d_E, d_F;
        d_V0.upload(V0.data(), V0.size());
        d_V1.upload(V1.data(), V1.size());
        d_E.upload(E.data(), E.size());
        d_F.upload(F.data(), F.size());

        // The device runs at most the cap; the narrow phase's own limit applies
        // when it is lower, and then reaching it settles a query, as on the
        // CPU.
        const long limit = narrow_phase_ccd.max_iterations;
        const bool capped =
            iteration_cap >= 0 && (limit < 0 || limit > iteration_cap);
        const long device_max_iterations = capped ? iteration_cap : limit;
        const double min_dist = min_distance.value_or(0.0);
        const double rescaling = narrow_phase_ccd.conservative_rescaling;

        DeviceBuffer<unsigned long long> earliest_toi;
        earliest_toi.resize(1);
        DeviceBuffer<unsigned int> counts; // unsettled, then kept, per kind
        counts.resize(4);
        DeviceBuffer<Unsettled> unsettled[2];
        size_t capacity[2];
        for (int k = 0; k < 2; ++k) {
            capacity[k] = views[k].size / 32 + 1024;
            unsettled[k].resize(capacity[k]);
        }

        unsigned int host_counts[4];
        // Rarely more queries are left unsettled than there is room for; we
        // then make room for all of them and run the pass again.
        for (int attempt = 0; attempt < 2; ++attempt) {
            earliest_toi.upload(&ONE_BITS, 1);
            counts.zero();
            const auto launch = [&](auto kind_tag, const int k) {
                constexpr Kind KIND = decltype(kind_tag)::value;
                if (views[k].size == 0) {
                    return;
                }
                additive_pass<T, KIND>
                    <<<kernel_grid_size(views[k].size), KERNEL_BLOCK_SIZE>>>(
                        d_V0.data(), d_V1.data(), d_E.data(), d_F.data(),
                        views[k].pairs, views[k].size, min_dist, rescaling,
                        device_max_iterations, capped, earliest_toi.data(),
                        unsettled[k].data(), counts.data() + k,
                        unsigned(capacity[k]));
                IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
            };
            launch(std::integral_constant<Kind, Kind::FACE_VERTEX>(), 0);
            launch(std::integral_constant<Kind, Kind::EDGE_EDGE>(), 1);
            counts.download(host_counts);

            bool fits = true;
            for (int k = 0; k < 2; ++k) {
                if (host_counts[k] > capacity[k]) {
                    capacity[k] = host_counts[k];
                    unsettled[k].resize(capacity[k]);
                    fits = false;
                }
            }
            if (fits) {
                break;
            }
        }
        stats.num_unsettled = size_t(host_counts[0]) + host_counts[1];

        // Only the unsettled queries that could still beat the earliest time
        // come back to the host.
        DeviceBuffer<Pair> kept[2];
        for (int k = 0; k < 2; ++k) {
            if (host_counts[k] == 0) {
                continue;
            }
            kept[k].resize(host_counts[k]);
            keep_contenders<<<
                kernel_grid_size(host_counts[k]), KERNEL_BLOCK_SIZE>>>(
                unsettled[k].data(), host_counts[k], earliest_toi.data(),
                kept[k].data(), counts.data() + 2 + k);
            IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
        }
        double device_toi;
        static_assert(sizeof(device_toi) == sizeof(unsigned long long));
        earliest_toi.download(
            reinterpret_cast<unsigned long long*>(&device_toi));
        counts.download(host_counts);

        // We download the pairs straight into the candidate vectors. This is
        // safe because both candidates are two ids in the same order as the
        // LBVH's pairs: (face, vertex) and (edge0, edge1).
        static_assert(
            std::is_trivially_copyable_v<FaceVertexCandidate>
            && sizeof(FaceVertexCandidate) == sizeof(Pair));
        static_assert(
            std::is_trivially_copyable_v<EdgeEdgeCandidate>
            && sizeof(EdgeEdgeCandidate) == sizeof(Pair));

        Candidates contenders;
        for (int k = 0; k < 2; ++k) {
            const unsigned int m = host_counts[2 + k];
            if (m == 0) {
                continue;
            }
            kept[k].resize(m);
            const auto download_into = [&](auto& out) {
                out.resize(m);
                kept[k].download(reinterpret_cast<Pair*>(out.data()));
            };
            if (k == 0) {
                download_into(contenders.fv_candidates);
            } else {
                download_into(contenders.ee_candidates);
            }
        }
        stats.num_cpu_queries = contenders.size();

        return contenders.compute_collision_free_stepsize(
            mesh, vertices_t0, vertices_t1, min_distance, narrow_phase_ccd,
            device_toi);
    }

} // namespace

double compute_collision_free_stepsize(
    const CollisionMesh& mesh,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    const std::optional<double> min_distance,
    LBVH* broad_phase,
    const AdditiveCCD& narrow_phase_ccd,
    const AdditiveCCDStepsizeOptions& options,
    AdditiveCCDStepsizeStats* stats)
{
    assert(vertices_t0.rows() == mesh.num_vertices());
    assert(vertices_t1.rows() == mesh.num_vertices());
    IPC_TOOLKIT_PROFILE_BLOCK("cuda::compute_collision_free_stepsize");

    std::unique_ptr<LBVH> default_broad_phase;
    if (broad_phase == nullptr) {
        default_broad_phase = std::make_unique<LBVH>();
        broad_phase = default_broad_phase.get();
    }

    if (min_distance.has_value()) {
        warn_min_distance_deprecated();
    }

    AdditiveCCDStepsizeStats local_stats;
    AdditiveCCDStepsizeStats& s = stats != nullptr ? *stats : local_stats;
    s = {};

    broad_phase->can_vertices_collide = mesh.can_collide;
    // TODO: Remove these restrictions once supported in the CUDA pipeline
    const bool on_device = vertices_t0.cols() == 3 // TODO: 2D point-edge CCD
        && mesh.num_codim_vertices() == 0 // TODO: point-point and point-edge
        && !mesh.has_thickness() // TODO: Pass thickness to the device pipeline
        && broad_phase->filters_on_device(); // TODO: Otherwise copies to CPU
    if (!on_device) {
        // The CPU pipeline is more general, and the device pipeline is not
        // worth the overhead for a single call.
        return cpu_stepsize(
            mesh, vertices_t0, vertices_t1, min_distance, *broad_phase,
            narrow_phase_ccd);
    }
    s.on_device = true;

    const bool is_float =
        options.precision == AdditiveCCDStepsizeOptions::Precision::FLOAT;
    const long cap = options.iteration_cap != 0 ? options.iteration_cap
                                                : (is_float ? 32 : 16);
    return is_float ? device_stepsize<float>(
                          mesh, vertices_t0, vertices_t1, min_distance,
                          *broad_phase, narrow_phase_ccd, cap, s)
                    : device_stepsize<double>(
                          mesh, vertices_t0, vertices_t1, min_distance,
                          *broad_phase, narrow_phase_ccd, cap, s);
}

} // namespace ipc::cuda
