#pragma once

#include <ipc/utils/eigen_ext.hpp>

#include <Eigen/Core>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace ipc {

// ─────────────────────────────────────────────────────────────────────────────
// CollisionFilter
//
// A type-erased, composable predicate: operator()(size_t vi, size_t vj) -> bool
//
//   CollisionFilter f = make_vertex_patches_filter(patches);
//   CollisionFilter g = make_static_obstacle_filter(n_dynamic);
//   CollisionFilter h = f & g;  // both conditions must hold
//   if (h(i, j)) { ... }
//
// Filters are value types implemented with std::function; copy cost depends on
// the stored callable.
//   operator|  → union        (true if EITHER filter passes)
//   operator&  → intersection (true if BOTH filters pass)
//   operator!  → negation
//
// The accept-all filter is represented by an EMPTY std::function rather than by
// a callable that returns true, so accepts_all() is a property of the filter's
// state (nothing can be desynchronized from it) and the common no-filter path
// costs a null check instead of an indirect call per pair. Composition
// short-circuits on it: `f | accept_all` is accept_all, `f & accept_all` is f.
//
// The built-in filters also keep what they test as data (see Term), and an
// intersection of them keeps every term. That lets code that cannot call a
// std::function, such as a GPU broad phase, evaluate the same filter itself.
// ─────────────────────────────────────────────────────────────────────────────

class CollisionFilter {
public:
    /// @brief One built-in condition on a vertex pair, stored as data.
    struct Term {
        enum class Kind : uint8_t {
            DIFFERENT_LABELS,  ///< labels[vi] != labels[vj]
            EITHER_BELOW,      ///< vi < n || vj < n
            EXACTLY_ONE_BELOW, ///< (vi < n) != (vj < n)
        };

        Kind kind = Kind::EITHER_BELOW;
        /// @brief The vertex-index threshold of the *_BELOW kinds.
        size_t n = 0;
        /// @brief The per-vertex labels of DIFFERENT_LABELS.
        std::shared_ptr<const Eigen::VectorXi> labels;

        /// @brief Whether vertices @p vi and @p vj pass this condition.
        bool accepts(size_t vi, size_t vj) const
        {
            switch (kind) {
            case Kind::DIFFERENT_LABELS:
                return (*labels)[vi] != (*labels)[vj];
            case Kind::EITHER_BELOW:
                return vi < n || vj < n;
            case Kind::EXACTLY_ONE_BELOW:
                return (vi < n) != (vj < n);
            default:
                return true;
            }
        }
    };

    // ── Construction ─────────────────────────────────────────────────────────

    /// @brief Default filter: accept all pairs.
    CollisionFilter() = default;

    /// @brief Construct from any callable bool(size_t, size_t).
    /// @note Disabled when Fn is CollisionFilter itself to avoid shadowing
    ///       the copy constructor.
    /// @note An empty std::function is the accept-all filter.
    template <
        typename Fn,
        typename = std::enable_if_t<
            std::is_invocable_r_v<bool, Fn, size_t, size_t>
            && !std::is_same_v<std::decay_t<Fn>, CollisionFilter>>>
    CollisionFilter(Fn&& fn) : m_fn(std::forward<Fn>(fn))
                             , m_has_terms(!m_fn)
    {
    }

    /// @brief Construct from one built-in condition.
    explicit CollisionFilter(Term term)
        : m_fn([term](size_t vi, size_t vj) { return term.accepts(vi, vj); })
        , m_terms { std::move(term) }
    {
    }

    // ── Call operator ────────────────────────────────────────────────────────

    /// @brief Test whether two vertices may collide.
    /// @param vi Index of the first vertex.
    /// @param vj Index of the second vertex.
    /// @return true if the pair should be considered for collision.
    bool operator()(size_t vi, size_t vj) const
    {
        return !m_fn || m_fn(vi, vj);
    }

    // ── Implicit conversion ──────────────────────────────────────────────────

    /// @brief Implicit conversion to std::function<bool(size_t, size_t)>.
    /// @note Always returns a callable function, even for the accept-all
    ///       filter (whose stored function is empty).
    operator std::function<bool(size_t, size_t)>() const
    {
        if (accepts_all()) {
            return [](size_t, size_t) { return true; };
        }
        return m_fn;
    }

    /// @brief Whether this filter accepts every pair.
    /// @return true for the default filter, for one constructed from an empty
    ///         std::function, and for any composition that reduces to one
    ///         (e.g. the union of two accept-all filters); false for any filter
    ///         holding a user-supplied callable, even one that happens to
    ///         return true for every pair.
    /// @note Used by GPU broad phases to skip host-side filtering entirely when
    ///       the device-emitted (connectivity-filtered) set is already exact.
    bool accepts_all() const { return !m_fn; }

    /// @brief This filter as an intersection of built-in terms.
    /// @return The terms (none for the accept-all filter), or nullptr when the
    ///         filter holds any other callable, including a union or a
    ///         negation.
    const std::vector<Term>* terms() const
    {
        return m_has_terms ? &m_terms : nullptr;
    }

    // ── Composition ──────────────────────────────────────────────────────────

    /// @brief Union: accept if EITHER filter passes.
    friend CollisionFilter operator|(CollisionFilter lhs, CollisionFilter rhs)
    {
        if (lhs.accepts_all() || rhs.accepts_all()) {
            return CollisionFilter(); // accept-all absorbs the union
        }
        return CollisionFilter([l = std::move(lhs.m_fn),
                                r = std::move(rhs.m_fn)](size_t vi, size_t vj) {
            return l(vi, vj) || r(vi, vj);
        });
    }

    /// @brief Intersection: accept only if BOTH filters pass.
    friend CollisionFilter operator&(CollisionFilter lhs, CollisionFilter rhs)
    {
        if (lhs.accepts_all()) {
            return rhs; // accept-all is the identity of the intersection
        }
        if (rhs.accepts_all()) {
            return lhs;
        }
        CollisionFilter result([l = std::move(lhs.m_fn),
                                r = std::move(rhs.m_fn)](size_t vi, size_t vj) {
            return l(vi, vj) && r(vi, vj);
        });
        if (lhs.m_has_terms && rhs.m_has_terms) {
            result.m_terms = std::move(lhs.m_terms);
            result.m_terms.insert(
                result.m_terms.end(), rhs.m_terms.begin(), rhs.m_terms.end());
            result.m_has_terms = true;
        }
        return result;
    }

    /// @brief Negation: accept only if this filter rejects.
    CollisionFilter operator!() const
    {
        if (accepts_all()) {
            return CollisionFilter([](size_t, size_t) { return false; });
        }
        return CollisionFilter(
            [f = m_fn](size_t vi, size_t vj) { return !f(vi, vj); });
    }

    /// @brief Compound union assignment.
    CollisionFilter& operator|=(CollisionFilter rhs)
    {
        return *this = *this | std::move(rhs);
    }

    /// @brief Compound intersection assignment.
    CollisionFilter& operator&=(CollisionFilter rhs)
    {
        return *this = *this & std::move(rhs);
    }

private:
    /// @brief The predicate; empty for the accept-all filter.
    std::function<bool(size_t, size_t)> m_fn;
    /// @brief The terms m_fn intersects, when m_has_terms.
    std::vector<Term> m_terms;
    /// @brief Whether m_fn is exactly the intersection of m_terms.
    bool m_has_terms = true;
};

// ─────────────────────────────────────────────────────────────────────────────
// Inline factory functions
// ─────────────────────────────────────────────────────────────────────────────

/// @brief Create a filter that only allows collisions between vertices in
///        different patches (e.g., different garment panels or bodies).
/// @param patch_ids Per-vertex patch label vector (one entry per vertex).
/// @return A CollisionFilter that blocks same-patch pairs.
inline CollisionFilter make_vertex_patches_filter(Eigen::VectorXi patch_ids)
{
    return CollisionFilter(
        CollisionFilter::Term {
            CollisionFilter::Term::Kind::DIFFERENT_LABELS, 0,
            std::make_shared<const Eigen::VectorXi>(std::move(patch_ids)) });
}

/// @brief Create a filter that prevents static obstacles from colliding with
///        each other. A vertex is considered "static" if its index is
///        >= n_dynamic. Pairs where both vertices are static are rejected.
/// @param n_dynamic Number of dynamic (simulated) vertices; static vertices
///        occupy indices [n_dynamic, n_verts).
/// @return A CollisionFilter that blocks static-static pairs.
inline CollisionFilter make_static_obstacle_filter(size_t n_dynamic)
{
    return CollisionFilter(
        CollisionFilter::Term { CollisionFilter::Term::Kind::EITHER_BELOW,
                                n_dynamic, nullptr });
}

/// @brief Create a filter that allows only mixed codimensional pairs —
///        one codimensional vertex and one non-codimensional vertex.
///        Rejects c-vertex/c-vertex and non-c/non-c pairs.
/// @param n_codim_vertices Number of codimensional vertices; they occupy
///        indices [0, nCV).
inline CollisionFilter make_codim_cross_filter(size_t n_codim_vertices)
{
    return CollisionFilter(
        CollisionFilter::Term { CollisionFilter::Term::Kind::EXACTLY_ONE_BELOW,
                                n_codim_vertices, nullptr });
}

/// @brief Create a filter that prevents self-collisions within a connected
///        component of the face mesh. Two vertices in the same connected
///        component are blocked; cross-component pairs are allowed.
/// @param faces Face index matrix (|F| × 3).
/// @return A CollisionFilter that blocks intra-component pairs.
/// @note Implemented in collision_filter.cpp (requires libigl internally).
CollisionFilter
make_connected_components_filter(Eigen::ConstRef<Eigen::MatrixXi> faces);

} // namespace ipc
