// ipc::cuda::LBVH construction: the vertex/edge/face boxes and their BVHs,
// built entirely on the device.

#include "lbvh.hpp"

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <ipc/broad_phase/cuda/lbvh_impl.cuh>
#include <ipc/broad_phase/details/lbvh_build.hpp>
#include <ipc/math/morton.hpp>
#include <ipc/utils/cuda/cuda_profiler.cuh>
#include <ipc/utils/cuda/device_utils.cuh>
#include <ipc/utils/logger.hpp>

#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_reduce.cuh>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>

#include <cassert>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

namespace ipc::cuda {

namespace {

    /// @brief Per-internal-node scratch used by the bottom-up build. We use a
    /// plain int counter instead of the host build's std::atomic<int> because
    /// atomicAdd() needs an int*; it supplies the same atomicity.
    using DeviceConstructionInfo = ipc::LBVH::ConstructionInfo<int>;

    using Domain = LBVH::Impl::Domain;
    static_assert(
        std::is_trivially_copyable_v<Domain>,
        "Domain is copied into kernel parameter space and reduced by CUB");

    struct DomainReduce {
        __host__ __device__ Domain
        operator()(const Domain& a, const Domain& b) const
        {
            Domain r;
#pragma unroll
            for (int k = 0; k < 3; ++k) {
                r.min[k] = fmin(a.min[k], b.min[k]);
                r.max[k] = fmax(a.max[k], b.max[k]);
            }
            return r;
        }
    };

    struct MakeDomain {
        const double* box_min;
        const double* box_max;
        __host__ __device__ Domain operator()(const int i) const
        {
            Domain d;
#pragma unroll
            for (int k = 0; k < 3; ++k) {
                d.min[k] = box_min[3 * i + k];
                d.max[k] = box_max[3 * i + k];
            }
            return d;
        }
    };

    /// @brief Box @p i's corner from a row-major array of 3-wide corners.
    __device__ inline Eigen::Array3d
    load_corner(const double* __restrict__ corners, const int i)
    {
        return Eigen::Array3d(
            corners[3 * i + 0], corners[3 * i + 1], corners[3 * i + 2]);
    }

    // -- Box building -------------------------------------------------------

    /// @brief One vertex box from the vertex's positions at t0 and t1; pass
    /// the same array twice for a static box.
    ///
    /// This matches AABB::from_point(p_t0, p_t1, r) bit-for-bit. We inflate
    /// with AABB::conservative_{lower,upper}_bound(), the same function the
    /// host calls. Taking the union before inflating is safe because
    /// nextafter is monotone, so it gives the same bound as inflating first.
    ///
    /// For 2D input, ipc::AABB stores a 3-wide array whose z component stays
    /// zero and is never inflated, so we write an exact 0.0 there too.
    ///
    /// With per-vertex inflation, the radius is inflation_radius +
    /// vertex_inflation[i], summed in the same order as the host's
    /// build_vertex_boxes() so the boxes stay bit-identical.
    ///
    /// @param vertices_t0 Positions at t0, column-major (dim * n).
    /// @param vertices_t1 Positions at t1, column-major (dim * n).
    /// @param n The number of vertices.
    /// @param dim The simulation dimension (2 or 3).
    /// @param inflation_radius The inflation radius.
    /// @param vertex_inflation Extra inflation per vertex (n), or nullptr.
    /// @param[out] box_min The box min corners (always 3 * n, row-major).
    /// @param[out] box_max The box max corners (always 3 * n, row-major).
    __global__ void build_vertex_boxes_kernel(
        const double* vertices_t0, // not __restrict__: may alias vertices_t1
        const double* vertices_t1,
        const int n,
        const int dim,
        const double inflation_radius,
        const double* __restrict__ vertex_inflation,
        double* __restrict__ box_min,
        double* __restrict__ box_max)
    {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) {
            return;
        }
        const double r = vertex_inflation == nullptr
            ? inflation_radius
            : (inflation_radius + vertex_inflation[i]);
#pragma unroll
        for (int k = 0; k < 3; ++k) {
            if (k < dim) {
                const double a = vertices_t0[k * n + i];
                const double b = vertices_t1[k * n + i];
                box_min[3 * i + k] =
                    AABB::conservative_lower_bound(fmin(a, b), r);
                box_max[3 * i + k] =
                    AABB::conservative_upper_bound(fmax(a, b), r);
            } else {
                box_min[3 * i + k] = 0.0;
                box_max[3 * i + k] = 0.0;
            }
        }
    }

    /// @brief Repack column-major (dim * n) positions into row-major, 3-wide positions (z = 0 when dim == 2).
    /// @param vertices The positions, column-major (dim * n).
    /// @param n The number of vertices.
    /// @param dim The simulation dimension (2 or 3).
    /// @param[out] positions The positions (3 * n, row-major).
    __global__ void pack_positions_kernel(
        const double* __restrict__ vertices,
        const int n,
        const int dim,
        double* __restrict__ positions)
    {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) {
            return;
        }
#pragma unroll
        for (int k = 0; k < 3; ++k) {
            positions[3 * i + k] = k < dim ? vertices[k * n + i] : 0.0;
        }
    }

    /// @brief One edge or face box as the union of its vertex boxes, i.e. the
    /// multi-box AABB constructor ipc::build_{edge,face}_boxes use.
    ///
    /// We fold from the last vertex so a face computes
    /// fmin(v0, fmin(v1, v2)), the host's nesting. fmin may pick either
    /// zero for fmin(-0.0, +0.0), so a different nesting could flip the sign
    /// of a zero bound and break bit-for-bit agreement with the host.
    ///
    /// @tparam N The vertex ids per primitive (2 or 3).
    /// @param conn The connectivity (N * n, row-major).
    template <int N>
    __global__ void build_primitive_boxes_kernel(
        const double* __restrict__ vbox_min,
        const double* __restrict__ vbox_max,
        const int32_t* __restrict__ conn,
        const int n,
        double* __restrict__ box_min,
        double* __restrict__ box_max)
    {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) {
            return;
        }
        int32_t ids[N];
#pragma unroll
        for (int j = 0; j < N; ++j) {
            ids[j] = conn[N * i + j];
        }
#pragma unroll
        for (int k = 0; k < 3; ++k) {
            double lo = vbox_min[3 * ids[N - 1] + k];
            double hi = vbox_max[3 * ids[N - 1] + k];
#pragma unroll
            for (int j = N - 2; j >= 0; --j) {
                lo = fmin(vbox_min[3 * ids[j] + k], lo);
                hi = fmax(vbox_max[3 * ids[j] + k], hi);
            }
            box_min[3 * i + k] = lo;
            box_max[3 * i + k] = hi;
        }
    }

    // -- Tree building ------------------------------------------------------

    /// @brief Compute one Morton code per box from its (normalized) center.
    /// Mirrors the compute_morton_codes block of ipc::LBVH::init_bvh.
    /// @param box_min The box min corners (3 * n, row-major).
    /// @param box_max The box max corners (3 * n, row-major).
    /// @param n The number of boxes.
    /// @param domain The Morton-normalization domain (device resident).
    /// @param dim The simulation dimension (2 or 3).
    /// @param[out] codes The Morton codes.
    /// @param[out] box_ids The box ids (the identity, to be sorted with codes).
    __global__ void compute_morton_codes_kernel(
        const double* __restrict__ box_min,
        const double* __restrict__ box_max,
        const int n,
        const Domain* __restrict__ domain,
        const int dim,
        uint64_t* __restrict__ codes,
        int32_t* __restrict__ box_ids)
    {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n) {
            return;
        }

        const Eigen::Array3d mesh_min = load_corner(domain->min, 0);
        const Eigen::Array3d mesh_max = load_corner(domain->max, 0);
        // The CPU computes this once per build. IEEE division is
        // deterministic, so computing it per thread gives the same reciprocal
        // and so the same codes.
        const Eigen::Array3d mesh_width_inv =
            ipc::morton_domain_width_inv(mesh_min, mesh_max);

        const Eigen::Array3d center =
            0.5 * (load_corner(box_min, i) + load_corner(box_max, i));

        codes[i] = ipc::morton_code(center, mesh_min, mesh_width_inv, dim);
        box_ids[i] = i;
    }

    /// @brief Single-pass bottom-up hierarchy + AABB build (Apetrei 2014).
    /// One thread per leaf runs ipc::details::build_hierarchy_from_leaf(),
    /// the same walk as the CPU build, with atomicAdd() and fences standing
    /// in for the host's std::atomic arrival.
    /// @param box_min The box min corners (3 * n, row-major).
    /// @param box_max The box max corners (3 * n, row-major).
    /// @param sorted_codes The Morton codes in sorted order.
    /// @param sorted_box_ids The box ids in Morton-sorted order.
    /// @param n_leaves The number of leaves.
    /// @param[out] nodes The BVH nodes.
    /// @param[out] rightmost The per-node rightmost-leaf indices.
    /// @param[in,out] infos The per-node construction scratch (zeroed).
    /// @param[out] root_idx The root's index.
    __global__ void build_hierarchy_kernel(
        const double* __restrict__ box_min,
        const double* __restrict__ box_max,
        const uint64_t* __restrict__ sorted_codes,
        const int32_t* __restrict__ sorted_box_ids,
        const int n_leaves,
        ipc::LBVH::Node* __restrict__ nodes,
        int32_t* __restrict__ rightmost,
        DeviceConstructionInfo* __restrict__ infos,
        int* __restrict__ root_idx)
    {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i >= n_leaves) {
            return;
        }

        const int32_t bid = sorted_box_ids[i];
        ipc::details::init_leaf_node(
            i, n_leaves, bid, load_corner(box_min, bid),
            load_corner(box_max, bid), nodes, rightmost);

        const int root = ipc::details::build_hierarchy_from_leaf(
            i, n_leaves, [sorted_codes](int k) { return sorted_codes[k]; },
            nodes, rightmost, infos,
            [](int& count) {
                // Release: publish this thread's child pointer, range endpoint
                // and leaf/subtree AABB before announcing arrival, so whoever
                // continues sees a complete child.
                __threadfence();
                const int previous = atomicAdd(&count, 1);
                if (previous != 0) {
                    // Acquire: this thread continues and reads the sibling's
                    // node, range endpoint and rightmost leaf. Those are
                    // ordinary loads, so without this fence they may be served
                    // from a stale L1 on another SM.
                    __threadfence();
                }
                return previous;
            });

        if (root >= 0) {
            *root_idx = root; // only one thread reaches the root
        }
    }

    /// @brief Swap the node and rightmost-leaf entries at index 0 and the root
    /// (single thread). See ipc::details::swap_root_to_zero(). We read the
    /// root from device memory so the build never round-trips through the
    /// host.
    /// @param nodes The BVH nodes.
    /// @param rightmost The per-node rightmost-leaf indices.
    /// @param root The root's index; a no-op if it is already 0 (or unset).
    __global__ void swap_root_kernel(
        ipc::LBVH::Node* __restrict__ nodes,
        int32_t* __restrict__ rightmost,
        const int* __restrict__ root)
    {
        if (blockIdx.x == 0 && threadIdx.x == 0 && *root > 0) {
            ipc::details::swap_root_to_zero(nodes, rightmost, *root);
        }
    }

    /// @brief After the root swap, rewrite left pointers that referenced the
    /// old node 0 to its new location. See ipc::details::patch_left_pointer().
    /// @param nodes The BVH nodes.
    /// @param num_nodes The number of nodes.
    /// @param root The new location of the old node 0; a no-op if the root was
    /// already 0 (or unset).
    __global__ void patch_left_kernel(
        ipc::LBVH::Node* __restrict__ nodes,
        const int num_nodes,
        const int* __restrict__ root)
    {
        const int i = blockIdx.x * blockDim.x + threadIdx.x;
        const int r = *root;
        if (i >= num_nodes || r <= 0) {
            return;
        }
        ipc::details::patch_left_pointer(nodes[i], r);
    }

    /// @brief Build one BVH on the device from device-resident box corners.
    /// Mirrors ipc::LBVH::init_bvh. Fully asynchronous: the caller
    /// synchronizes once after all three trees.
    /// @param impl The pimpl whose scratch buffers to use.
    /// @param d_box_min The box min corners (3 * n, row-major, device).
    /// @param d_box_max The box max corners (3 * n, row-major, device).
    /// @param n The number of boxes (leaves).
    /// @param dim The simulation dimension (2 or 3).
    /// @param[out] bvh The BVH to build.
    /// @param[out] d_root Where to write the root's index (device); -1 if the
    /// build never reaches a root.
    void build_tree(
        LBVH::Impl& impl,
        const double* d_box_min,
        const double* d_box_max,
        const int n,
        const int dim,
        LBVH::Impl::DeviceBVH& bvh,
        int* d_root)
    {
        if (n == 0) {
            bvh.clear();
            return;
        }

        const size_t num_nodes = size_t(2) * n - 1;
        {
            IPC_TOOLKIT_PROFILE_BLOCK_CUDA("resize_bvh");
            bvh.nodes.resize(num_nodes);
            bvh.rightmost_leaves.resize(num_nodes);

            for (auto& codes : impl.morton_codes) {
                codes.resize(n);
            }
            for (auto& ids : impl.box_ids) {
                ids.resize(n);
            }
            // Only the visitation counts need zeroing.
            impl.construction_infos.resize(num_nodes);
            impl.construction_infos.zero();
            IPC_TOOLKIT_CUDA_CHECK(cudaMemsetAsync(d_root, 0xFF, sizeof(int)));
        }

        {
            IPC_TOOLKIT_PROFILE_BLOCK_CUDA("compute_morton_codes");
            compute_morton_codes_kernel<<<
                kernel_grid_size(n), KERNEL_BLOCK_SIZE>>>(
                d_box_min, d_box_max, n, impl.domain.data(), dim,
                impl.morton_codes[0].data(), impl.box_ids[0].data());
            IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
        }

        // A radix sort ping-pongs between two buffers per sequence. The input
        // starts in [0], and the number of passes decides which buffer ends
        // up sorted, so we read it back from Current() instead of assuming.
        cub::DoubleBuffer<uint64_t> keys(
            impl.morton_codes[0].data(), impl.morton_codes[1].data());
        cub::DoubleBuffer<int32_t> values(
            impl.box_ids[0].data(), impl.box_ids[1].data());

        // We keep CUB's scratch in a persistent buffer so the build allocates
        // nothing; thrust::sort_by_key would cudaMalloc it on every call.
        {
            IPC_TOOLKIT_PROFILE_BLOCK_CUDA("sort_morton_codes");
            size_t temp_bytes = 0;
            IPC_TOOLKIT_CUDA_CHECK(
                cub::DeviceRadixSort::SortPairs(
                    nullptr, temp_bytes, keys, values, n));
            impl.sort_temp.resize(temp_bytes);
            IPC_TOOLKIT_CUDA_CHECK(
                cub::DeviceRadixSort::SortPairs(
                    impl.sort_temp.data(), temp_bytes, keys, values, n));
        }

        {
            IPC_TOOLKIT_PROFILE_BLOCK_CUDA("build_hierarchy");
            build_hierarchy_kernel<<<kernel_grid_size(n), KERNEL_BLOCK_SIZE>>>(
                d_box_min, d_box_max, keys.Current(), values.Current(), n,
                bvh.nodes.data(), bvh.rightmost_leaves.data(),
                impl.construction_infos.data(), d_root);
            IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
        }

        {
            IPC_TOOLKIT_PROFILE_BLOCK_CUDA("patch_root");
            swap_root_kernel<<<1, 1>>>(
                bvh.nodes.data(), bvh.rightmost_leaves.data(), d_root);
            IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());

            patch_left_kernel<<<
                kernel_grid_size(num_nodes), KERNEL_BLOCK_SIZE>>>(
                bvh.nodes.data(), static_cast<int>(num_nodes), d_root);
            IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
        }
    }

    /// @brief Reduce the Morton-normalization domain over the device-resident
    /// vertex box corners into impl.domain. This is the quantity
    /// BroadPhase::compute_mesh_aabb() computes on the host, from the same
    /// boxes and seeds; min and max are order-independent, so the two agree
    /// bit-for-bit.
    void compute_domain(LBVH::Impl& impl, const int n_vertices)
    {
        IPC_TOOLKIT_PROFILE_BLOCK_CUDA("compute_domain");

        Domain init;
        for (int k = 0; k < 3; ++k) {
            init.min[k] = std::numeric_limits<double>::max();
            init.max[k] = std::numeric_limits<double>::lowest();
        }

        const auto domains = thrust::make_transform_iterator(
            thrust::counting_iterator<int>(0),
            MakeDomain { impl.vbox_min.data(), impl.vbox_max.data() });

        impl.domain.resize(1);
        size_t temp_bytes = 0;
        IPC_TOOLKIT_CUDA_CHECK(
            cub::DeviceReduce::Reduce(
                nullptr, temp_bytes, domains, impl.domain.data(), n_vertices,
                DomainReduce {}, init));
        impl.reduce_temp.resize(temp_bytes);
        IPC_TOOLKIT_CUDA_CHECK(
            cub::DeviceReduce::Reduce(
                impl.reduce_temp.data(), temp_bytes, domains,
                impl.domain.data(), n_vertices, DomainReduce {}, init));
    }

    /// @brief Upload vertex positions column-major, straight from the matrix
    /// when it is contiguous (no host transpose).
    void upload_vertices(
        Eigen::ConstRef<Eigen::MatrixXd> vertices, DeviceBuffer<double>& d)
    {
        IPC_TOOLKIT_PROFILE_BLOCK("upload_vertices");

        const size_t n = static_cast<size_t>(vertices.size());
        if (vertices.innerStride() == 1
            && vertices.outerStride() == vertices.rows()) {
            d.upload(vertices.data(), n);
        } else {
            const Eigen::MatrixXd contiguous = vertices;
            d.upload(contiguous.data(), n);
        }
    }

    /// @brief Flatten an integer connectivity matrix (rowwise) to row-major
    /// 32-bit ids on the host, and upload the same array to the device.
    template <int COLS>
    void upload_connectivity(
        Eigen::ConstRef<Eigen::MatrixXi> M,
        std::vector<int32_t>& h,
        DeviceBuffer<int32_t>& d)
    {
        IPC_TOOLKIT_PROFILE_BLOCK("upload_connectivity");

        const size_t n = M.rows();
        h.resize(COLS * n);
        for (size_t i = 0; i < n; ++i) {
            for (int k = 0; k < COLS; ++k) {
                h[COLS * i + k] = static_cast<int32_t>(M(i, k));
            }
        }
        d.upload(h.data(), h.size());
    }

    /// @brief Build the edge or face boxes from the vertex boxes.
    /// @tparam N The vertex ids per primitive (2 or 3).
    template <int N>
    void build_primitive_boxes(
        const LBVH::Impl& impl,
        const DeviceBuffer<int32_t>& conn,
        const int n,
        DeviceBuffer<double>& box_min,
        DeviceBuffer<double>& box_max)
    {
        box_min.resize(3 * size_t(n));
        box_max.resize(3 * size_t(n));
        if (n == 0) {
            return;
        }
        build_primitive_boxes_kernel<N>
            <<<kernel_grid_size(n), KERNEL_BLOCK_SIZE>>>(
                impl.vbox_min.data(), impl.vbox_max.data(), conn.data(), n,
                box_min.data(), box_max.data());
        IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
    }

    /// @brief Copy a device BVH to the host. ipc::LBVH::Node holds only floats
    /// and ints, so a bytewise copy is its copy.
    void to_host(
        const LBVH::Impl::DeviceBVH& bvh,
        ipc::LBVH::Nodes& nodes,
        ipc::LBVH::RightmostLeaves& rightmost_leaves)
    {
        nodes.resize(bvh.nodes.size());
        rightmost_leaves.resize(bvh.rightmost_leaves.size());
        bvh.nodes.download(nodes.data());
        bvh.rightmost_leaves.download(rightmost_leaves.data());
    }

    /// @brief Given device-resident vertex boxes (impl.vbox_min/max), build the
    /// edge/face boxes and all three BVHs. Shared by every build() overload.
    /// @param impl The pimpl to fill (output).
    /// @param dim The simulation dimension (2 or 3).
    /// @param n_vertices The number of vertices.
    /// @param edges The mesh edges.
    /// @param faces The mesh faces.
    void build_from_vertex_boxes(
        LBVH::Impl& impl,
        const int dim,
        const int n_vertices,
        Eigen::ConstRef<Eigen::MatrixXi> edges,
        Eigen::ConstRef<Eigen::MatrixXi> faces)
    {
        assert(edges.size() == 0 || edges.cols() == 2);
        assert(faces.size() == 0 || faces.cols() == 3);

        const int n_edges = static_cast<int>(edges.rows());
        const int n_faces = static_cast<int>(faces.rows());

        upload_connectivity<2>(edges, impl.h_edges, impl.edges);
        upload_connectivity<3>(faces, impl.h_faces, impl.faces);

        {
            IPC_TOOLKIT_PROFILE_BLOCK_CUDA("build_edge_face_boxes");
            build_primitive_boxes<2>(
                impl, impl.edges, n_edges, impl.ebox_min, impl.ebox_max);
            build_primitive_boxes<3>(
                impl, impl.faces, n_faces, impl.fbox_min, impl.fbox_max);
        }

        // The CPU normalizes all three BVHs by the vertex box domain.
        compute_domain(impl, n_vertices);

        impl.roots.resize(3);
        build_tree(
            impl, impl.vbox_min.data(), impl.vbox_max.data(), n_vertices, dim,
            impl.vertex_bvh, impl.roots.data() + 0);
        build_tree(
            impl, impl.ebox_min.data(), impl.ebox_max.data(), n_edges, dim,
            impl.edge_bvh, impl.roots.data() + 1);
        build_tree(
            impl, impl.fbox_min.data(), impl.fbox_max.data(), n_faces, dim,
            impl.face_bvh, impl.roots.data() + 2);

        // The one synchronization of the build: it surfaces any kernel fault
        // and lets us read back all three roots at once.
        {
            IPC_TOOLKIT_PROFILE_BLOCK("synchronize_and_read_roots");
            IPC_TOOLKIT_CUDA_CHECK(cudaDeviceSynchronize());
        }

        // A hierarchy build that never reaches its root leaves -1 behind. The
        // traversal always starts at node 0, which would then be an arbitrary
        // interior node and silently drop every candidate outside its
        // subtree, so we refuse to hand out such a tree.
        int roots[3];
        impl.roots.download(roots);
        const int n_leaves[3] = { n_vertices, n_edges, n_faces };
        for (int k = 0; k < 3; ++k) {
            if (n_leaves[k] > 0 && roots[k] < 0) {
                log_and_throw_error(
                    "ipc::cuda::LBVH: the device hierarchy build did not "
                    "reach a root (tree {} of 3, {} leaves); the BVH is "
                    "malformed",
                    k, n_leaves[k]);
            }
        }
    }

} // namespace

// ---------------------------------------------------------------------------

LBVH::LBVH() : ipc::BroadPhase(), m_impl(std::make_unique<Impl>()) { }

LBVH::~LBVH() = default;

// ipc::BroadPhase declares a destructor and so has no move operations, and
// moving it as a whole would copy its std::function, which may throw. We move
// its members individually instead, which cannot. The moved-from object is
// left cleared (no Impl, dim 0, default filter); impl() re-seeds it on use.

LBVH::LBVH(LBVH&& other) noexcept
    : ipc::BroadPhase()
    , m_impl(std::move(other.m_impl))
{
    can_vertices_collide = std::move(other.can_vertices_collide);
    other.can_vertices_collide = CollisionFilter();
    dim = other.dim;
    other.dim = 0;
}

LBVH& LBVH::operator=(LBVH&& other) noexcept
{
    if (this != &other) {
        m_impl = std::move(other.m_impl);
        can_vertices_collide = std::move(other.can_vertices_collide);
        other.can_vertices_collide = CollisionFilter();
        dim = other.dim;
        other.dim = 0;
    }
    return *this;
}

LBVH::Impl& LBVH::impl() const
{
    if (!m_impl) {
        m_impl = std::make_unique<Impl>();
    }
    return *m_impl;
}

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces,
    const double inflation_radius)
{
    build(vertices, edges, faces, inflation_radius, Eigen::VectorXd());
}

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces,
    const double inflation_radius)
{
    build(
        vertices_t0, vertices_t1, edges, faces, inflation_radius,
        Eigen::VectorXd());
}

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces,
    const double inflation_radius,
    Eigen::ConstRef<Eigen::VectorXd> vertex_inflation)
{
    // A static box is a temporal one whose endpoints coincide. The dynamic
    // build notices the two refs alias and uploads the vertices only once.
    build(vertices, vertices, edges, faces, inflation_radius, vertex_inflation);

    // The dynamic build's clear() forgot any earlier positions. The ones now
    // resident in vertices_t0 are column-major and dim-wide; the filtered
    // detects want them row-major and 3-wide.
    const int n_vertices = static_cast<int>(vertices.rows());
    if (n_vertices == 0) {
        return;
    }
    IPC_TOOLKIT_PROFILE_BLOCK("pack_positions");
    Impl& device = impl();
    device.static_positions.resize(3 * size_t(n_vertices));
    pack_positions_kernel<<<kernel_grid_size(n_vertices), KERNEL_BLOCK_SIZE>>>(
        device.vertices_t0.data(), n_vertices, dim,
        device.static_positions.data());
    IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
}

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t0,
    Eigen::ConstRef<Eigen::MatrixXd> vertices_t1,
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces,
    const double inflation_radius,
    Eigen::ConstRef<Eigen::VectorXd> vertex_inflation)
{
    IPC_TOOLKIT_PROFILE_BLOCK("cuda::LBVH::build");

    assert(vertices_t0.rows() == vertices_t1.rows());
    assert(
        vertex_inflation.size() == 0
        || vertex_inflation.size() == vertices_t0.rows());
    assert(vertices_t0.cols() == vertices_t1.cols());
    assert(vertices_t0.rows() <= std::numeric_limits<int32_t>::max());

    clear();

    assert(vertices_t0.cols() == 2 || vertices_t0.cols() == 3);
    dim = static_cast<uint8_t>(vertices_t0.cols());

    const int n_vertices = static_cast<int>(vertices_t0.rows());
    if (n_vertices == 0) {
        return;
    }

    Impl& device = impl();
    upload_vertices(vertices_t0, device.vertices_t0);

    // The static build passes the same matrix twice, so we upload it once and
    // point the kernel's t1 at the t0 copy.
    const bool same_vertices = vertices_t0.data() == vertices_t1.data()
        && vertices_t0.outerStride() == vertices_t1.outerStride();
    if (!same_vertices) {
        upload_vertices(vertices_t1, device.vertices_t1);
    }
    const double* d_vertices_t1 =
        same_vertices ? device.vertices_t0.data() : device.vertices_t1.data();

    const double* d_vertex_inflation = nullptr;
    if (vertex_inflation.size() != 0) {
        device.vertex_inflation.upload(
            vertex_inflation.data(), size_t(vertex_inflation.size()));
        d_vertex_inflation = device.vertex_inflation.data();
    }

    {
        IPC_TOOLKIT_PROFILE_BLOCK_CUDA("build_vertex_boxes");
        device.vbox_min.resize(3 * size_t(n_vertices));
        device.vbox_max.resize(3 * size_t(n_vertices));
        build_vertex_boxes_kernel<<<
            kernel_grid_size(n_vertices), KERNEL_BLOCK_SIZE>>>(
            device.vertices_t0.data(), d_vertices_t1, n_vertices, dim,
            inflation_radius, d_vertex_inflation, device.vbox_min.data(),
            device.vbox_max.data());
        IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());
    }

    build_from_vertex_boxes(device, dim, n_vertices, edges, faces);
}

void LBVH::build(
    Eigen::ConstRef<Eigen::MatrixXi> edges,
    Eigen::ConstRef<Eigen::MatrixXi> faces)
{
    // BroadPhase::build(const AABBs&, edges, faces, dim) has cleared us and
    // filled vertex_boxes and dim.
    assert(dim == 2 || dim == 3);
    assert(vertex_boxes.size() <= std::numeric_limits<int32_t>::max());

    const int n_vertices = static_cast<int>(vertex_boxes.size());
    if (n_vertices == 0) {
        return;
    }

    std::vector<double> h_min(3 * size_t(n_vertices));
    std::vector<double> h_max(3 * size_t(n_vertices));
    for (int i = 0; i < n_vertices; ++i) {
        for (int k = 0; k < 3; ++k) {
            h_min[3 * size_t(i) + k] = vertex_boxes[i].min[k];
            h_max[3 * size_t(i) + k] = vertex_boxes[i].max[k];
        }
    }
    Impl& device = impl();
    device.vbox_min.upload(h_min.data(), h_min.size());
    device.vbox_max.upload(h_max.data(), h_max.size());

    build_from_vertex_boxes(device, dim, n_vertices, edges, faces);

    // As in ipc::LBVH: the host boxes are redundant once the trees exist.
    vertex_boxes.clear();
}

void LBVH::clear()
{
    ipc::BroadPhase::clear();
    if (m_impl) { // a moved-from object has nothing to clear
        m_impl->clear();
    }
}

size_t LBVH::num_vertex_nodes() const { return impl().vertex_bvh.nodes.size(); }

size_t LBVH::num_edge_nodes() const { return impl().edge_bvh.nodes.size(); }

size_t LBVH::num_face_nodes() const { return impl().face_bvh.nodes.size(); }

void LBVH::vertex_nodes_to_host(
    ipc::LBVH::Nodes& nodes, ipc::LBVH::RightmostLeaves& rightmost_leaves) const
{
    to_host(impl().vertex_bvh, nodes, rightmost_leaves);
}

void LBVH::edge_nodes_to_host(
    ipc::LBVH::Nodes& nodes, ipc::LBVH::RightmostLeaves& rightmost_leaves) const
{
    to_host(impl().edge_bvh, nodes, rightmost_leaves);
}

void LBVH::face_nodes_to_host(
    ipc::LBVH::Nodes& nodes, ipc::LBVH::RightmostLeaves& rightmost_leaves) const
{
    to_host(impl().face_bvh, nodes, rightmost_leaves);
}

} // namespace ipc::cuda

#endif // IPC_TOOLKIT_WITH_CUDA
