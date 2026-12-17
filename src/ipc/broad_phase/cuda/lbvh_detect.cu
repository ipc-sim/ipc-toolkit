// ipc::cuda::LBVH candidate detection: the BVH traversal, the shared-vertex
// exclusion, the user vertex filter, and the distance cull, run on the device.

#include "lbvh.hpp"

#ifdef IPC_TOOLKIT_WITH_CUDA

#include <ipc/broad_phase/cuda/lbvh_impl.cuh>
#include <ipc/broad_phase/details/connectivity_filters.hpp>
#include <ipc/broad_phase/details/distance_cull.hpp>
#include <ipc/broad_phase/details/lbvh_traverse.hpp>
#include <ipc/utils/cuda/cuda_profiler.cuh>
#include <ipc/utils/cuda/device_utils.cuh>
#include <ipc/utils/logger.hpp>

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <optional>
#include <type_traits>
#include <vector>

namespace ipc::cuda {

namespace {

    using DeviceCandidates = LBVH::Impl::DeviceCandidates;
    /// @brief A pointer to one of LBVH::Impl's candidate buffers. Spelled out
    /// in a declaration, nvcc rewrites it into one GCC rejects as
    /// -Werror=parentheses, so we only ever use this alias.
    using CandidateBuffer = DeviceCandidates LBVH::Impl::*;

    // -- Device helpers -----------------------------------------------------

    /// @brief Load a primitive's vertex ids into registers: a vertex's id is
    /// itself; an edge's or a face's come from its connectivity row. We fully
    /// unroll the loop so the array is only indexed by constants and stays in
    /// registers instead of spilling to local memory.
    /// @tparam N The number of vertex ids per primitive (1, 2, or 3).
    /// @param prim The primitive id.
    /// @param conn The connectivity (N ids per primitive, row-major); unused
    /// and may be null for N == 1.
    /// @param[out] ids The primitive's vertex ids.
    template <int N>
    __device__ inline void load_vertex_ids(
        const int32_t prim, const int32_t* __restrict__ conn, int32_t (&ids)[N])
    {
        if constexpr (N == 1) {
            ids[0] = prim;
        } else {
            assert(conn != nullptr);
#pragma unroll
            for (int k = 0; k < N; ++k) {
                ids[k] = conn[N * prim + k];
            }
        }
    }

    /// @brief Append a pair via an atomic counter. We write only if the slot
    /// is within capacity, but the counter still advances on overflow so the
    /// caller learns the required size. The counter and capacity are 64-bit so
    /// neither can wrap or truncate.
    /// @tparam SWAP_ORDER Emit (node_prim, query_prim) instead.
    template <bool SWAP_ORDER>
    __device__ inline void emit_pair(
        const int32_t query_prim,
        const int32_t node_prim,
        LBVH::CandidatePair* __restrict__ out_pairs,
        unsigned long long* __restrict__ counter,
        const unsigned long long capacity)
    {
        const unsigned long long slot = atomicAdd(counter, 1ULL);
        if (slot < capacity) {
            out_pairs[slot] = SWAP_ORDER
                ? LBVH::CandidatePair { node_prim, query_prim }
                : LBVH::CandidatePair { query_prim, node_prim };
        }
    }

    // -- Vertex filter ------------------------------------------------------

    /// @brief The vertex filter in a form the traversal evaluates on the
    /// device: the intersection of a CollisionFilter's terms (none for the
    /// accept-all filter). Passed to the kernel by value.
    struct DeviceVertexFilter {
        struct Term {
            CollisionFilter::Term::Kind kind;
            /// The *_BELOW threshold. Signed so it compares with the
            /// device's int32_t vertex ids without a sign conversion.
            long long n;
            const int* labels; ///< Device labels of DIFFERENT_LABELS.
        };

        Term terms[LBVH::Impl::MAX_FILTER_TERMS];
        int n_terms = 0;

        /// @brief Mirrors CollisionFilter::Term::accepts(), for every term.
        __device__ bool accepts(const int32_t vi, const int32_t vj) const
        {
            for (int k = 0; k < n_terms; ++k) {
                const Term& t = terms[k];

                bool pass;
                switch (t.kind) {
                case CollisionFilter::Term::Kind::DIFFERENT_LABELS:
                    pass = t.labels[vi] != t.labels[vj];
                    break;
                case CollisionFilter::Term::Kind::EITHER_BELOW:
                    pass = vi < t.n || vj < t.n;
                    break;
                case CollisionFilter::Term::Kind::EXACTLY_ONE_BELOW:
                    pass = (vi < t.n) != (vj < t.n);
                    break;
                default:
                    pass = true;
                    break;
                }

                if (!pass) {
                    return false;
                }
            }
            return true;
        }
    };

    /// @brief Whether the filter passes for at least one pair of vertices
    /// drawn from two primitives, as ipc::details::any_vertex_pair_can_collide
    /// does on the host. Every term is symmetric, so the order of the two
    /// primitives does not matter.
    /// @param a The first primitive's vertex ids.
    /// @param a_offset Added to @p a's ids before filtering.
    /// @param b The second primitive's vertex ids.
    /// @param b_offset Added to @p b's ids before filtering.
    template <int NA, int NB>
    __device__ inline bool any_vertex_pair_accepted(
        const DeviceVertexFilter& filter,
        const int32_t (&a)[NA],
        const int32_t a_offset,
        const int32_t (&b)[NB],
        const int32_t b_offset)
    {
#pragma unroll
        for (int i = 0; i < NA; ++i) {
#pragma unroll
            for (int j = 0; j < NB; ++j) {
                if (filter.accepts(a[i] + a_offset, b[j] + b_offset)) {
                    return true;
                }
            }
        }
        return false;
    }

    /// @brief A filter's terms, if the device can evaluate it.
    /// @return The terms (none for the accept-all filter), or nullptr when the
    /// filter is not an intersection of at most MAX_FILTER_TERMS built-in
    /// terms.
    const std::vector<CollisionFilter::Term>*
    device_terms(const CollisionFilter& filter)
    {
        const std::vector<CollisionFilter::Term>* terms = filter.terms();
        if (terms == nullptr
            || terms->size() > size_t(LBVH::Impl::MAX_FILTER_TERMS)) {
            return nullptr;
        }
        return terms;
    }

    /// @brief Put a vertex filter on the device, if it can go there.
    ///
    /// We upload a label array only when it changes. Each term slot keeps the
    /// host array it last uploaded, which also keeps that array alive, so its
    /// address cannot be reused by another array and is a sound cache key.
    ///
    /// @param impl The pimpl; the caller must hold impl.mutex.
    /// @param filter The filter.
    /// @param n_ids The vertex ids the filter will see are [0, n_ids).
    /// @param[out] out The device form of @p filter; accept-all when it cannot
    /// be evaluated on the device.
    /// @return Whether @p filter can be evaluated on the device.
    bool upload_vertex_filter(
        LBVH::Impl& impl,
        const CollisionFilter& filter,
        const size_t n_ids,
        DeviceVertexFilter& out)
    {
        out.n_terms = 0;
        const std::vector<CollisionFilter::Term>* terms = device_terms(filter);

        // Free the label slots this filter does not use, so a replaced
        // filter's labels are not held on the host or the device.
        for (size_t k = 0; k < size_t(LBVH::Impl::MAX_FILTER_TERMS); ++k) {
            const bool uses_labels = terms != nullptr && k < terms->size()
                && (*terms)[k].kind
                    == CollisionFilter::Term::Kind::DIFFERENT_LABELS;
            if (!uses_labels) {
                impl.filter_label_sources[k].reset();
                impl.filter_labels[k].release();
            }
        }
        if (terms == nullptr) {
            return false;
        }

        for (size_t k = 0; k < terms->size(); ++k) {
            const CollisionFilter::Term& term = (*terms)[k];
            DeviceVertexFilter::Term& t = out.terms[k];
            t.kind = term.kind;
            t.n = static_cast<long long>(std::min<size_t>(
                term.n, size_t(std::numeric_limits<long long>::max())));
            t.labels = nullptr;
            if (term.kind == CollisionFilter::Term::Kind::DIFFERENT_LABELS) {
                if (size_t(term.labels->size()) < n_ids) {
                    log_and_throw_error(
                        "ipc::cuda::LBVH: the collision filter labels {} "
                        "vertices, but the query filters vertex ids up to {}",
                        term.labels->size(), n_ids);
                }
                if (impl.filter_label_sources[k] != term.labels) {
                    impl.filter_labels[k].upload(
                        term.labels->data(), size_t(term.labels->size()));
                    impl.filter_label_sources[k] = term.labels;
                }
                t.labels = impl.filter_labels[k].data();
            }
        }
        out.n_terms = static_cast<int>(terms->size());
        return true;
    }

    // -- Traversal ----------------------------------------------------------

    /// @brief One thread per source leaf: descend the target BVH and append
    /// every AABB-overlapping (source_prim, target_prim) pair that passes the
    /// filters to the output arrays. The descent is
    /// ipc::details::traverse_lbvh() and the shared-vertex exclusion
    /// ipc::details::share_vertex(), both shared with the CPU ipc::LBVH.
    /// @tparam Q The Query; see there for its parameters.
    /// @tparam FILTER_VERTICES Apply @p filter; off when it accepts all, so
    /// the vertex ids are loaded only when something needs them.
    /// @param source_leaves The source BVH's leaves, which are the queries.
    /// @param n_source_leaves The number of source leaves.
    /// @param target The BVH to descend.
    /// @param target_size The number of nodes in the target BVH.
    /// @param target_rightmost The target's per-node rightmost-leaf indices.
    /// @param source_conn The source connectivity (null for vertices).
    /// @param target_conn The target connectivity (null for vertices).
    /// @param filter The vertex filter.
    /// @param source_offset Added to the source's vertex ids for @p filter.
    /// @param target_offset Added to the target's vertex ids for @p filter.
    /// @param positions The vertex positions for the distance cull (row-major,
    /// 3 per vertex); never read when cull_sq < 0, so it may be null then.
    /// @param cull_sq The squared distance-filter threshold, or < 0 for none.
    /// @param[out] out_pairs The emitted pairs.
    /// @param[in,out] counter The emitted-pair counter.
    /// @param capacity The output arrays' capacity.
    template <typename Q, bool FILTER_VERTICES>
    __global__ void traverse_kernel(
        const ipc::LBVH::Node* __restrict__ source_leaves,
        const int n_source_leaves,
        const ipc::LBVH::Node* __restrict__ target,
        const int target_size,
        const int32_t* __restrict__ target_rightmost,
        const int32_t* __restrict__ source_conn,
        const int32_t* __restrict__ target_conn,
        const DeviceVertexFilter filter,
        const int32_t source_offset,
        const int32_t target_offset,
        const double* __restrict__ positions,
        const double cull_sq,
        LBVH::CandidatePair* __restrict__ out_pairs,
        unsigned long long* __restrict__ counter,
        const unsigned long long capacity)
    {
        constexpr bool LOAD_IDS = Q::EXCLUDE_SHARED_VERTICES || FILTER_VERTICES;

        const int s = blockIdx.x * blockDim.x + threadIdx.x;
        if (s >= n_source_leaves) {
            return;
        }
        const ipc::LBVH::Node query = source_leaves[s];

        [[maybe_unused]] int32_t query_ids[Q::SOURCE_COUNT];
        if constexpr (LOAD_IDS) {
            load_vertex_ids<Q::SOURCE_COUNT>(
                query.primitive_id, source_conn, query_ids);
        }

        ipc::details::traverse_lbvh<Q::TRIANGULAR>(
            s, target, target_size, target_rightmost,
            [&](const ipc::LBVH::Node& node) { return node.intersects(query); },
            [&](const ipc::LBVH::Node& leaf, const int /*leaf_idx*/,
                const bool /*intersects*/) {
                if constexpr (LOAD_IDS) {
                    int32_t leaf_ids[Q::TARGET_COUNT];
                    load_vertex_ids<Q::TARGET_COUNT>(
                        leaf.primitive_id, target_conn, leaf_ids);
                    if constexpr (Q::EXCLUDE_SHARED_VERTICES) {
                        if (ipc::details::share_vertex(query_ids, leaf_ids)) {
                            return;
                        }
                    }
                    if constexpr (FILTER_VERTICES) {
                        if (!any_vertex_pair_accepted(
                                filter, query_ids, source_offset, leaf_ids,
                                target_offset)) {
                            return;
                        }
                    }
                    if constexpr (Q::CULL_BY_DISTANCE) {
                        // The same ipc:: distance functions the CPU path
                        // calls, in double, so the two backends cull
                        // identically (up to floating-point contraction; see
                        // culled_by_distance).
                        const auto point_d = [&](const int32_t v) {
                            return Eigen::Vector3d(
                                positions[3 * v], positions[3 * v + 1],
                                positions[3 * v + 2]);
                        };
                        if (ipc::details::culled_by_distance<
                                Q::SOURCE_COUNT, Q::TARGET_COUNT>(
                                query_ids, leaf_ids, point_d, cull_sq)) {
                            return;
                        }
                    }
                }
                emit_pair<Q::SWAP_ORDER>(
                    query.primitive_id, leaf.primitive_id, out_pairs, counter,
                    capacity);
            });
    }

    /// @brief A BVH by its primitive's vertex count (1, 2, or 3).
    template <int N> const LBVH::Impl::DeviceBVH& bvh_of(const LBVH::Impl& impl)
    {
        if constexpr (N == 1) {
            return impl.vertex_bvh;
        } else if constexpr (N == 2) {
            return impl.edge_bvh;
        } else {
            return impl.face_bvh;
        }
    }

    /// @brief The device connectivity of a primitive type (null for vertices).
    template <int N> const int32_t* device_conn_of(const LBVH::Impl& impl)
    {
        if constexpr (N == 1) {
            return nullptr;
        } else if constexpr (N == 2) {
            return impl.edges.data();
        } else {
            return impl.faces.data();
        }
    }

    /// @brief How one query is traversed. The source LBVH's leaves of one
    /// primitive type descend the target LBVH's BVH of another, and every
    /// pair is written to the target's buffer. A self query is one whose
    /// source and target are the same LBVH.
    /// @tparam N_SOURCE The vertex ids per source primitive (1, 2, or 3).
    /// @tparam N_TARGET The vertex ids per target primitive (1, 2, or 3).
    /// @tparam IS_TRIANGULAR A BVH against itself: skip subtrees left of the
    /// query, so each pair is found once.
    /// @tparam IS_SWAPPED Emit (target_prim, source_prim) instead.
    /// @tparam EXCLUDES_SHARED Drop pairs that share a vertex. A two-tree
    /// query turns this off, because its two LBVHs number their vertices
    /// independently, so equal ids there are not the same vertex.
    /// @tparam BUFFER The target's candidate buffer to fill.
    template <
        int N_SOURCE,
        int N_TARGET,
        bool IS_TRIANGULAR,
        bool IS_SWAPPED,
        bool EXCLUDES_SHARED,
        CandidateBuffer BUFFER>
    struct Query {
        static constexpr int SOURCE_COUNT = N_SOURCE;
        static constexpr int TARGET_COUNT = N_TARGET;
        static constexpr bool TRIANGULAR = IS_TRIANGULAR;
        static constexpr bool SWAP_ORDER = IS_SWAPPED;
        static constexpr bool EXCLUDE_SHARED_VERTICES = EXCLUDES_SHARED;
        /// Only a self query culls by distance (BroadPhase::DistanceFilter):
        /// a two-tree query's LBVHs keep separate positions, so one array
        /// cannot serve both of its vertex numberings.
        static constexpr bool CULL_BY_DISTANCE = EXCLUDES_SHARED
            && ipc::details::has_primitive_distance_v<N_SOURCE, N_TARGET>;
        static constexpr CandidateBuffer CANDIDATES = BUFFER;
    };

    /// @brief How one self-query candidate type is traversed. Each tuple is
    /// stated once here and drives both the host-materializing and the
    /// device-view detect paths, so the two cannot disagree. The iteration
    /// direction mirrors ipc::LBVH.
    template <typename Candidate> struct SelfQuery;

    template <
        int N_SOURCE,
        int N_TARGET,
        bool IS_TRIANGULAR,
        bool IS_SWAPPED,
        CandidateBuffer BUFFER>
    using SelfTraversal = Query<
        N_SOURCE,
        N_TARGET,
        IS_TRIANGULAR,
        IS_SWAPPED,
        /*EXCLUDES_SHARED=*/true,
        BUFFER>;

    template <>
    struct SelfQuery<VertexVertexCandidate>
        : SelfTraversal<1, 1, true, false, &LBVH::Impl::vv_candidates> { };

    // In 2D and for codimensional edge-vertex collisions there are more
    // vertices than edges, so we iterate over the edges.
    template <>
    struct SelfQuery<EdgeVertexCandidate>
        : SelfTraversal<2, 1, false, false, &LBVH::Impl::ev_candidates> { };

    template <>
    struct SelfQuery<EdgeEdgeCandidate>
        : SelfTraversal<2, 2, true, false, &LBVH::Impl::ee_candidates> { };

    // A mesh has about twice as many faces as vertices, so we iterate over
    // the vertices and swap so the pair is (face, vertex).
    template <>
    struct SelfQuery<FaceVertexCandidate>
        : SelfTraversal<1, 3, false, true, &LBVH::Impl::fv_candidates> { };

    // A mesh has about 3 edges for every 2 faces, so we iterate over the
    // faces and swap so the pair is (edge, face).
    template <>
    struct SelfQuery<EdgeFaceCandidate>
        : SelfTraversal<3, 2, false, true, &LBVH::Impl::ef_candidates> { };

    template <>
    struct SelfQuery<FaceFaceCandidate>
        : SelfTraversal<3, 3, true, false, &LBVH::Impl::ff_candidates> { };

    /// @brief How one two-tree query is traversed. The other LBVH is the
    /// source and this LBVH the target, as in ipc::LBVH's queries against
    /// LBVH::Leaves, and the pair is emitted in the candidate type's order.
    /// @tparam N_THIS The vertex count of this LBVH's primitive.
    /// @tparam N_OTHER The vertex count of the other LBVH's primitive.
    /// @tparam THIS_FIRST Whether the candidate lists this LBVH's primitive
    /// first. The other LBVH is the source, so this is a swap.
    template <int N_THIS, int N_OTHER, bool THIS_FIRST>
    struct TwoTreeQuery : Query<
                              N_OTHER,
                              N_THIS,
                              /*IS_TRIANGULAR=*/false,
                              THIS_FIRST,
                              /*EXCLUDES_SHARED=*/false,
                              &LBVH::Impl::two_tree_candidates> {
        static constexpr int THIS_COUNT = N_THIS;
        static constexpr int OTHER_COUNT = N_OTHER;
    };

    // Named <this primitive><other primitive>, like LBVH's detect_*(other).
    using TwoTreeVV = TwoTreeQuery<1, 1, true>;
    using TwoTreeEV = TwoTreeQuery<2, 1, true>;
    using TwoTreeVE = TwoTreeQuery<1, 2, false>;
    using TwoTreeEE = TwoTreeQuery<2, 2, true>;
    using TwoTreeFV = TwoTreeQuery<3, 1, true>;
    using TwoTreeVF = TwoTreeQuery<1, 3, false>;
    using TwoTreeEF = TwoTreeQuery<2, 3, true>;
    using TwoTreeFE = TwoTreeQuery<3, 2, false>;
    using TwoTreeFF = TwoTreeQuery<3, 3, true>;

    /// @brief Run the device traversal of a query, leaving the emitted pairs
    /// device-resident in the target's buffer.
    ///
    /// We size the first pass from the buffer's high-water mark (the largest
    /// count any earlier call on this object needed), or a guess of 8 pairs
    /// per source leaf, whichever is larger. The kernel counts every pair it
    /// finds but writes only those that fit, so if the first pass overflows,
    /// the exact count is known and a second pass always fits. Only the first
    /// call, or a call whose count exceeds every prior one, pays for it.
    ///
    /// @tparam Q The Query.
    /// @param target The target LBVH's pimpl; the caller must hold its mutex.
    /// @param source The source LBVH's pimpl, which is only read.
    /// @param filter The vertex filter; applied only when it has terms.
    /// @param offsets Where each LBVH's vertices sit in the filter's ids.
    /// @param cull_sq The squared distance-filter threshold, or < 0 for none;
    /// ignored unless Q::CULL_BY_DISTANCE.
    /// @return The number of candidate pairs emitted.
    template <typename Q>
    size_t launch_traversal(
        LBVH::Impl& target,
        const LBVH::Impl& source,
        const DeviceVertexFilter& filter,
        const LBVH::VertexOffsets& offsets,
        const double cull_sq)
    {
        IPC_TOOLKIT_PROFILE_BLOCK("traverse");

        DeviceCandidates& buf = target.*Q::CANDIDATES;
        const LBVH::Impl::DeviceBVH& source_bvh =
            bvh_of<Q::SOURCE_COUNT>(source);
        const LBVH::Impl::DeviceBVH& target_bvh =
            bvh_of<Q::TARGET_COUNT>(target);

        buf.clear();

        const int n_source_leaves = source_bvh.n_leaves();
        const int target_size = static_cast<int>(target_bvh.nodes.size());
        // A triangular query needs two primitives: one cannot collide with
        // itself.
        if (n_source_leaves == 0 || target_size == 0
            || (Q::TRIANGULAR && n_source_leaves < 2)) {
            return 0;
        }
        // Leaves occupy the upper half of the node array.
        const ipc::LBVH::Node* source_leaves =
            source_bvh.nodes.data() + (n_source_leaves - 1);

        const double* positions = nullptr;
        double query_cull_sq = -1;
        if constexpr (Q::CULL_BY_DISTANCE) {
            positions = target.static_positions.data();
            query_cull_sq = cull_sq;
        }

        size_t capacity = std::max(
            { buf.pairs.capacity(), size_t(1024),
              size_t(8) * static_cast<size_t>(n_source_leaves) });
        target.counter.resize(1);

        unsigned long long count = 0;
        for (int pass = 0; pass < 2; ++pass) {
            buf.pairs.reserve(capacity);
            target.counter.zero();

            const auto launch = [&](auto filter_vertices) {
                traverse_kernel<Q, decltype(filter_vertices)::value>
                    <<<kernel_grid_size(n_source_leaves), KERNEL_BLOCK_SIZE>>>(
                        source_leaves, n_source_leaves, target_bvh.nodes.data(),
                        target_size, target_bvh.rightmost_leaves.data(),
                        device_conn_of<Q::SOURCE_COUNT>(source),
                        device_conn_of<Q::TARGET_COUNT>(target), filter,
                        static_cast<int32_t>(offsets.other),
                        static_cast<int32_t>(offsets.self), positions,
                        query_cull_sq, buf.pairs.data(), target.counter.data(),
                        static_cast<unsigned long long>(capacity));
            };
            if (filter.n_terms > 0) {
                launch(std::true_type());
            } else {
                launch(std::false_type());
            }
            IPC_TOOLKIT_CUDA_CHECK(cudaGetLastError());

            target.counter.download(&count); // synchronizes
            if (count <= capacity) {
                break;
            }

            logger().warn(
                "[ipc::cuda::LBVH] candidate count {} exceeded preallocated "
                "capacity {}; re-running with the exact size (this cost is "
                "amortized: later calls reuse the learned capacity)",
                count, capacity);
            capacity = static_cast<size_t>(count);
        }
        if (count > capacity) {
            // The count is a deterministic function of the two trees, so the
            // second pass must fit; anything else is a device fault.
            log_and_throw_error(
                "ipc::cuda::LBVH: the candidate count changed between two "
                "identical traversals ({} > capacity {})",
                count, capacity);
        }

        buf.count = static_cast<size_t>(count);
        buf.pairs.resize(buf.count);
        return buf.count;
    }

    /// @brief The number of vertex ids a query's filter sees, after checking
    /// that every offset id fits the device's 32-bit ids.
    size_t filter_id_count(
        const LBVH::Impl& target,
        const LBVH::Impl& source,
        const LBVH::VertexOffsets& offsets)
    {
        const size_t target_end =
            size_t(offsets.self) + size_t(target.vertex_bvh.n_leaves());
        const size_t source_end =
            size_t(offsets.other) + size_t(source.vertex_bvh.n_leaves());
        const size_t n_ids = std::max(target_end, source_end);
        if (n_ids > size_t(std::numeric_limits<int32_t>::max())) {
            log_and_throw_error(
                "ipc::cuda::LBVH: offset vertex ids reach {}, past the "
                "device's 32-bit ids",
                n_ids);
        }
        return n_ids;
    }

    /// @brief Put the filter on the device and run a query.
    /// @tparam Q The Query.
    /// @param target The target LBVH's pimpl; the caller must hold its mutex.
    /// @param source The source LBVH's pimpl, which is only read.
    /// @param filter The vertex filter.
    /// @param offsets Where each LBVH's vertices sit in the filter's ids.
    /// @param cull_sq The squared distance-filter threshold, or < 0 for none.
    /// @param[out] filtered_on_device Whether the device applied @p filter.
    /// @return The number of candidate pairs emitted.
    template <typename Q>
    size_t run_query(
        LBVH::Impl& target,
        const LBVH::Impl& source,
        const CollisionFilter& filter,
        const LBVH::VertexOffsets& offsets,
        const double cull_sq,
        bool& filtered_on_device)
    {
        DeviceVertexFilter device_filter;
        filtered_on_device = upload_vertex_filter(
            target, filter, filter_id_count(target, source, offsets),
            device_filter);
        return launch_traversal<Q>(
            target, source, device_filter, offsets, cull_sq);
    }

    // -- Detection ----------------------------------------------------------

    /// @brief The squared threshold for a query, or -1 for no culling: when no
    /// filter is given, or when the last build was not a static one and so
    /// left no positions to measure from.
    double cull_threshold_sq(
        const LBVH::Impl& impl,
        const std::optional<BroadPhase::DistanceFilter>& distance_filter)
    {
        if (!distance_filter.has_value() || impl.static_positions.empty()) {
            return -1;
        }
        return distance_filter->threshold_sq();
    }

    /// @brief Whether a candidate set can be copied straight from the device
    /// into the host output.
    ///
    /// The device writes two int32 ids per candidate and the host candidate
    /// types are two index_t in the same order, so when index_t is 32 bits the
    /// whole set is one memcpy. We also check the layout once at runtime, so
    /// reordering a candidate's members falls back to building them one by
    /// one instead of silently producing garbage.
    template <typename Candidate> bool can_copy_pairs_directly()
    {
        if constexpr (
            std::is_trivially_copyable_v<Candidate>
            && sizeof(Candidate) == sizeof(LBVH::CandidatePair)
            && alignof(Candidate) >= alignof(LBVH::CandidatePair)) {
            static const bool matches = []() {
                const Candidate candidate(1, 2);
                const LBVH::CandidatePair pair { 1, 2 };
                return std::memcmp(&candidate, &pair, sizeof(pair)) == 0;
            }();
            return matches;
        } else {
            return false;
        }
    }

    /// @brief Copy the device-resident candidate pairs to host Candidate
    /// objects, keeping those @p can_collide accepts.
    /// @param buf The device pairs.
    /// @param keep_all Keep every pair without calling @p can_collide, as
    /// when the device set is already exact.
    /// @param can_collide The predicate applied when @p keep_all is false.
    /// @param[out] out The materialized candidates (cleared first).
    template <typename Candidate, typename CanCollide>
    void materialize(
        const DeviceCandidates& buf,
        const bool keep_all,
        const CanCollide& can_collide,
        CandidateVector<Candidate>& out)
    {
        out.clear();
        const size_t count = buf.count;
        if (count == 0) {
            return;
        }

        if (keep_all && can_copy_pairs_directly<Candidate>()) {
            IPC_TOOLKIT_PROFILE_BLOCK("copy_candidates_to_host");
            out.resize(count);
            buf.pairs.download(
                reinterpret_cast<LBVH::CandidatePair*>(out.data()));
            return;
        }

        std::vector<LBVH::CandidatePair> h_pairs(count);
        {
            IPC_TOOLKIT_PROFILE_BLOCK("download_pairs");
            buf.pairs.download(h_pairs.data());
        }

        IPC_TOOLKIT_PROFILE_BLOCK("construct_candidates");
        out.reserve(count);
        for (const LBVH::CandidatePair& p : h_pairs) {
            if (keep_all || can_collide(p.a, p.b)) {
                out.emplace_back(p.a, p.b);
            }
        }
    }

    /// @brief Run a query on the device, then materialize it on the host,
    /// trimming it there with @p can_collide if the device could not apply
    /// the filter.
    template <typename Q, typename Candidate, typename CanCollide>
    void detect_host(
        LBVH::Impl& target,
        const LBVH::Impl& source,
        const CollisionFilter& filter,
        const LBVH::VertexOffsets& offsets,
        const CanCollide& can_collide,
        CandidateVector<Candidate>& out,
        const double cull_sq = -1)
    {
        // The detect_*() methods are const on the BroadPhase interface, so a
        // caller may run two at once on one object. Every one of them writes
        // the target's pair counter and candidate buffer, so we serialize
        // them, and hold the lock through the copy to the host so another
        // call cannot overwrite the buffer mid-copy.
        const std::lock_guard<std::mutex> lock(target.mutex);
        IPC_TOOLKIT_PROFILE_BLOCK("cuda::LBVH::detect_candidates");
        bool filtered_on_device = false;
        run_query<Q>(
            target, source, filter, offsets, cull_sq, filtered_on_device);
        materialize(
            target.*Q::CANDIDATES, filtered_on_device, can_collide, out);
    }

    /// @brief Run a query on the device and return a view of the result.
    template <typename Q>
    LBVH::DeviceCandidateView detect_device(
        LBVH::Impl& target,
        const LBVH::Impl& source,
        const CollisionFilter& filter,
        const LBVH::VertexOffsets& offsets = {},
        const double cull_sq = -1)
    {
        // Same lock as detect_host(). It ends with the call, so the returned
        // view is only as safe as the caller's own ordering of later
        // detect_*() calls (see DeviceCandidateView).
        const std::lock_guard<std::mutex> lock(target.mutex);
        bool filtered_on_device = false;
        const size_t count = run_query<Q>(
            target, source, filter, offsets, cull_sq, filtered_on_device);
        const DeviceCandidates& buf = target.*Q::CANDIDATES;
        return LBVH::DeviceCandidateView { count ? buf.pairs.data() : nullptr,
                                           count };
    }

    /// @brief A primitive's vertex ids, from the host connectivity, shifted
    /// by @p offset.
    template <int N>
    void host_vertex_ids(
        const LBVH::Impl& impl,
        const size_t prim,
        const index_t offset,
        index_t (&ids)[N])
    {
        if constexpr (N == 1) {
            ids[0] = static_cast<index_t>(prim) + offset;
        } else {
            const std::vector<int32_t>& conn =
                N == 2 ? impl.h_edges : impl.h_faces;
            for (int k = 0; k < N; ++k) {
                ids[k] = static_cast<index_t>(conn[N * prim + k]) + offset;
            }
        }
    }

    /// @brief Run a two-tree query and materialize it on the host. When the
    /// device could not apply @p filter, we trim the pairs here with the
    /// vertex ids in the filter's numbering.
    template <typename Q, typename Candidate>
    void detect_two_tree_host(
        LBVH::Impl& self,
        const LBVH::Impl& other,
        const CollisionFilter& filter,
        const LBVH::VertexOffsets& offsets,
        CandidateVector<Candidate>& out)
    {
        detect_host<Q>(
            self, other, filter, offsets,
            [&](size_t a, size_t b) {
                index_t this_ids[Q::THIS_COUNT];
                index_t other_ids[Q::OTHER_COUNT];
                host_vertex_ids(
                    self, Q::SWAP_ORDER ? a : b, offsets.self, this_ids);
                host_vertex_ids(
                    other, Q::SWAP_ORDER ? b : a, offsets.other, other_ids);
                return ipc::details::any_vertex_pair_can_collide(
                    this_ids, other_ids, filter);
            },
            out);
    }

} // namespace

// ---------------------------------------------------------------------------
// BroadPhase interface. Device BVH descent + device connectivity filter; the
// user vertex filter runs on the device when it can, and on the host if not.

void LBVH::detect_vertex_vertex_candidates(
    CandidateVector<VertexVertexCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    detect_host<SelfQuery<VertexVertexCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        [this](size_t a, size_t b) { return can_vertices_collide(a, b); },
        candidates, cull_threshold_sq(impl(), distance_filter));
}

void LBVH::detect_edge_vertex_candidates(
    CandidateVector<EdgeVertexCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    detect_host<SelfQuery<EdgeVertexCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        [this](size_t a, size_t b) { return can_edge_vertex_collide(a, b); },
        candidates, cull_threshold_sq(impl(), distance_filter));
}

void LBVH::detect_edge_edge_candidates(
    CandidateVector<EdgeEdgeCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    detect_host<SelfQuery<EdgeEdgeCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        [this](size_t a, size_t b) { return can_edges_collide(a, b); },
        candidates, cull_threshold_sq(impl(), distance_filter));
}

void LBVH::detect_face_vertex_candidates(
    CandidateVector<FaceVertexCandidate>& candidates,
    const std::optional<DistanceFilter>& distance_filter) const
{
    detect_host<SelfQuery<FaceVertexCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        [this](size_t a, size_t b) { return can_face_vertex_collide(a, b); },
        candidates, cull_threshold_sq(impl(), distance_filter));
}

void LBVH::detect_edge_face_candidates(
    CandidateVector<EdgeFaceCandidate>& candidates) const
{
    detect_host<SelfQuery<EdgeFaceCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        [this](size_t a, size_t b) { return can_edge_face_collide(a, b); },
        candidates);
}

void LBVH::detect_face_face_candidates(
    CandidateVector<FaceFaceCandidate>& candidates) const
{
    detect_host<SelfQuery<FaceFaceCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        [this](size_t a, size_t b) { return can_faces_collide(a, b); },
        candidates);
}

// ---------------------------------------------------------------------------
// Device-resident candidate accessors.

LBVH::DeviceCandidateView LBVH::detect_vertex_vertex_candidates_device(
    const std::optional<DistanceFilter>& distance_filter) const
{
    return detect_device<SelfQuery<VertexVertexCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        cull_threshold_sq(impl(), distance_filter));
}

LBVH::DeviceCandidateView LBVH::detect_edge_vertex_candidates_device(
    const std::optional<DistanceFilter>& distance_filter) const
{
    return detect_device<SelfQuery<EdgeVertexCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        cull_threshold_sq(impl(), distance_filter));
}

LBVH::DeviceCandidateView LBVH::detect_edge_edge_candidates_device(
    const std::optional<DistanceFilter>& distance_filter) const
{
    return detect_device<SelfQuery<EdgeEdgeCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        cull_threshold_sq(impl(), distance_filter));
}

LBVH::DeviceCandidateView LBVH::detect_face_vertex_candidates_device(
    const std::optional<DistanceFilter>& distance_filter) const
{
    return detect_device<SelfQuery<FaceVertexCandidate>>(
        impl(), impl(), can_vertices_collide, {},
        cull_threshold_sq(impl(), distance_filter));
}

LBVH::DeviceCandidateView LBVH::detect_edge_face_candidates_device() const
{
    return detect_device<SelfQuery<EdgeFaceCandidate>>(
        impl(), impl(), can_vertices_collide);
}

LBVH::DeviceCandidateView LBVH::detect_face_face_candidates_device() const
{
    return detect_device<SelfQuery<FaceFaceCandidate>>(
        impl(), impl(), can_vertices_collide);
}

// ---------------------------------------------------------------------------
// Two-tree queries. The other LBVH's leaves descend this LBVH's BVHs.

void LBVH::detect_vertex_vertex_candidates(
    const LBVH& other,
    CandidateVector<VertexVertexCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeVV>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_edge_vertex_candidates(
    const LBVH& other,
    CandidateVector<EdgeVertexCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeEV>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_vertex_edge_candidates(
    const LBVH& other,
    CandidateVector<EdgeVertexCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeVE>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_edge_edge_candidates(
    const LBVH& other,
    CandidateVector<EdgeEdgeCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeEE>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_face_vertex_candidates(
    const LBVH& other,
    CandidateVector<FaceVertexCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeFV>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_vertex_face_candidates(
    const LBVH& other,
    CandidateVector<FaceVertexCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeVF>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_edge_face_candidates(
    const LBVH& other,
    CandidateVector<EdgeFaceCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeEF>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_face_edge_candidates(
    const LBVH& other,
    CandidateVector<EdgeFaceCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeFE>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

void LBVH::detect_face_face_candidates(
    const LBVH& other,
    CandidateVector<FaceFaceCandidate>& candidates,
    const VertexOffsets offsets) const
{
    detect_two_tree_host<TwoTreeFF>(
        impl(), other.impl(), can_vertices_collide, offsets, candidates);
}

LBVH::DeviceCandidateView LBVH::detect_vertex_vertex_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeVV>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_edge_vertex_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeEV>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_vertex_edge_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeVE>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_edge_edge_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeEE>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_face_vertex_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeFV>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_vertex_face_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeVF>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_edge_face_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeEF>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_face_edge_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeFE>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

LBVH::DeviceCandidateView LBVH::detect_face_face_candidates_device(
    const LBVH& other, const VertexOffsets offsets) const
{
    return detect_device<TwoTreeFF>(
        impl(), other.impl(), can_vertices_collide, offsets);
}

// ---------------------------------------------------------------------------
// Host-side can_*_collide filters (mesh connectivity + user vertex filter).
// Mirror ipc::LBVH's overrides, backed by the host connectivity copies. The
// ids arrive from device memory, so the bounds asserts catch a host/device
// desync at the traversal.

bool LBVH::can_edge_vertex_collide(size_t ei, size_t vi) const
{
    const std::vector<int32_t>& edges = impl().h_edges;
    assert(2 * ei + 1 < edges.size());

    return ipc::details::can_edge_vertex_collide(
        edges[2 * ei], edges[2 * ei + 1], vi, can_vertices_collide);
}

bool LBVH::can_edges_collide(size_t eai, size_t ebi) const
{
    const std::vector<int32_t>& edges = impl().h_edges;
    assert(2 * eai + 1 < edges.size());
    assert(2 * ebi + 1 < edges.size());

    return ipc::details::can_edges_collide(
        edges[2 * eai], edges[2 * eai + 1], edges[2 * ebi], edges[2 * ebi + 1],
        can_vertices_collide);
}

bool LBVH::can_face_vertex_collide(size_t fi, size_t vi) const
{
    const std::vector<int32_t>& faces = impl().h_faces;
    assert(3 * fi + 2 < faces.size());

    return ipc::details::can_face_vertex_collide(
        faces[3 * fi], faces[3 * fi + 1], faces[3 * fi + 2], vi,
        can_vertices_collide);
}

bool LBVH::can_edge_face_collide(size_t ei, size_t fi) const
{
    const std::vector<int32_t>& edges = impl().h_edges;
    const std::vector<int32_t>& faces = impl().h_faces;
    assert(2 * ei + 1 < edges.size());
    assert(3 * fi + 2 < faces.size());

    return ipc::details::can_edge_face_collide(
        edges[2 * ei], edges[2 * ei + 1], faces[3 * fi], faces[3 * fi + 1],
        faces[3 * fi + 2], can_vertices_collide);
}

bool LBVH::can_faces_collide(size_t fai, size_t fbi) const
{
    const std::vector<int32_t>& faces = impl().h_faces;
    assert(3 * fai + 2 < faces.size());
    assert(3 * fbi + 2 < faces.size());

    return ipc::details::can_faces_collide(
        faces[3 * fai], faces[3 * fai + 1], faces[3 * fai + 2], faces[3 * fbi],
        faces[3 * fbi + 1], faces[3 * fbi + 2], can_vertices_collide);
}

bool LBVH::filters_on_device() const
{
    return device_terms(can_vertices_collide) != nullptr;
}

} // namespace ipc::cuda

#endif // IPC_TOOLKIT_WITH_CUDA
