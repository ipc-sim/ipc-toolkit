#pragma once

#include <ipc/config.hpp>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include <cassert>
#include <type_traits>

namespace Eigen {
template <typename T> using RowRef = Ref<T, 0, Eigen::InnerStride<>>;
template <typename T> using ConstRef = const Ref<const T>&;
template <typename T> using ConstRowRef = const RowRef<const T>&;
} // namespace Eigen

namespace ipc {

/**
 * \defgroup eigen_ext Eigen Extensions
 * \brief Extensions to Eigen types for IPC.
 * @{
 */

/// @brief An array of boolean scalars
using ArrayXb = Eigen::Array<bool, Eigen::Dynamic, 1>;
/// @brief A Vector of boolean scalars
using VectorXb = Eigen::Matrix<bool, Eigen::Dynamic, 1>;
/// @brief A Vector of boolean scalars with a fixed size of 3x1
using Vector3b = Eigen::Matrix<bool, 3, 1>;
/// @brief A dynamic size matrix of boolean scalars
using MatrixXb = Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic>;

/// @brief A dynamic size vector with a fixed maximum size.
/// @tparam T The type of the vector elements.
/// @tparam MAX_DIM The maximum size of the vector.
template <typename T, int MAX_DIM>
using VectorMax =
    Eigen::Matrix<T, Eigen::Dynamic, 1, Eigen::ColMajor, MAX_DIM, 1>;

/// @brief A dynamic size row vector with a fixed maximum size.
/// @tparam T The type of the vector elements.
/// @tparam MAX_DIM The maximum size of the vector.
template <typename T, int MAX_DIM>
using RowVectorMax =
    Eigen::Matrix<T, 1, Eigen::Dynamic, Eigen::RowMajor, 1, MAX_DIM>;

/// @brief A static size matrix of size of 1×1
using Vector1f = Eigen::Vector<float, 1>;
/// @brief A static size matrix of size of 1×1
using Vector1d = Eigen::Vector<double, 1>;
/// @brief A static size matrix of size of 6×1
using Vector6f = Eigen::Vector<float, 6>;
/// @brief A static size matrix of size of 6×1
using Vector6d = Eigen::Vector<double, 6>;
/// @brief A static size matrix of size of 9×1
using Vector9f = Eigen::Vector<float, 9>;
/// @brief A static size matrix of size of 9×1
using Vector9d = Eigen::Vector<double, 9>;
/// @brief A static size matrix of size of 12×1
using Vector12f = Eigen::Vector<float, 12>;
/// @brief A static size matrix of size of 12×1
using Vector12d = Eigen::Vector<double, 12>;
/// @brief A static size matrix of size of 15×1
using Vector15f = Eigen::Vector<float, 15>;
/// @brief A static size matrix of size of 15×1
using Vector15d = Eigen::Vector<double, 15>;

/// @brief A static size matrix of size of 6×6
using Matrix6f = Eigen::Matrix<float, 6, 6>;
/// @brief A static size matrix of size of 6×6
using Matrix6d = Eigen::Matrix<double, 6, 6>;
/// @brief A static size matrix of size of 9×9
using Matrix9f = Eigen::Matrix<float, 9, 9>;
/// @brief A static size matrix of size of 9×9
using Matrix9d = Eigen::Matrix<double, 9, 9>;
/// @brief A static size matrix of size of 12×12
using Matrix12f = Eigen::Matrix<float, 12, 12>;
/// @brief A static size matrix of size of 12×12
using Matrix12d = Eigen::Matrix<double, 12, 12>;
/// @brief A static size matrix of size of 15×15
using Matrix15f = Eigen::Matrix<float, 15, 15>;
/// @brief A static size matrix of size of 15×15
using Matrix15d = Eigen::Matrix<double, 15, 15>;

/// @brief A dynamic size matrix with a fixed maximum size of 3×1
template <typename T> using VectorMax2 = VectorMax<T, 2>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×1
template <typename T> using VectorMax3 = VectorMax<T, 3>;
/// @brief A dynamic size matrix with a fixed maximum size of 4×1
template <typename T> using VectorMax4 = VectorMax<T, 4>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×1
template <typename T> using VectorMax6 = VectorMax<T, 6>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×1
template <typename T> using VectorMax9 = VectorMax<T, 9>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×1
template <typename T> using VectorMax12 = VectorMax<T, 12>;

/// @brief A dynamic size matrix with a fixed maximum size of 2×1
using VectorMax2f = VectorMax2<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 2×1
using VectorMax2d = VectorMax2<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×1
using VectorMax3f = VectorMax3<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×1
using VectorMax3d = VectorMax3<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×1
using VectorMax3i = VectorMax3<int>;
/// @brief A dynamic size matrix with a fixed maximum size of 4×1
using VectorMax4f = VectorMax4<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 4×1
using VectorMax4d = VectorMax4<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 4×1
using VectorMax4i = VectorMax4<int>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×1
using VectorMax6f = VectorMax6<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×1
using VectorMax6d = VectorMax6<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×1
using VectorMax6b = VectorMax6<bool>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×1
using VectorMax9f = VectorMax9<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×1
using VectorMax9d = VectorMax9<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×1
using VectorMax12f = VectorMax12<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×1
using VectorMax12d = VectorMax12<double>;

/// @brief A dynamic size matrix with a fixed maximum size of 1×2
template <typename T> using RowVectorMax2 = RowVectorMax<T, 2>;
/// @brief A dynamic size matrix with a fixed maximum size of 1×3
template <typename T> using RowVectorMax3 = RowVectorMax<T, 3>;

/// @brief A dynamic size matrix with a fixed maximum size of 1×2
using RowVectorMax2d = RowVectorMax2<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 1×3
using RowVectorMax3d = RowVectorMax3<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×1
using RowVectorMax6d = RowVectorMax<double, 6>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×1
using RowVectorMax9d = RowVectorMax<double, 9>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×1
using RowVectorMax12d = RowVectorMax<double, 12>;

template <typename T, int MAX_ROWS, int MAX_COLS>
using MatrixMax = Eigen::Matrix<
    T,
    Eigen::Dynamic,
    Eigen::Dynamic,
    Eigen::ColMajor,
    MAX_ROWS,
    MAX_COLS>;

/// @brief A dynamic size matrix with a fixed maximum size of 3×3
template <typename T> using MatrixMax2 = MatrixMax<T, 2, 2>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×3
template <typename T> using MatrixMax3 = MatrixMax<T, 3, 3>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×6
template <typename T> using MatrixMax6 = MatrixMax<T, 6, 6>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×9
template <typename T> using MatrixMax9 = MatrixMax<T, 9, 9>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×12
template <typename T> using MatrixMax12 = MatrixMax<T, 12, 12>;

/// @brief A dynamic size matrix with a fixed maximum size of 2×2
using MatrixMax2f = MatrixMax2<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 2×2
using MatrixMax2d = MatrixMax2<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×3
using MatrixMax3f = MatrixMax3<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 3×3
using MatrixMax3d = MatrixMax3<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×6
using MatrixMax6f = MatrixMax6<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 6×6
using MatrixMax6d = MatrixMax6<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×9
using MatrixMax9f = MatrixMax9<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 9×9
using MatrixMax9d = MatrixMax9<double>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×12
using MatrixMax12f = MatrixMax12<float>;
/// @brief A dynamic size matrix with a fixed maximum size of 12×12
using MatrixMax12d = MatrixMax12<double>;

/// @brief A dynamic size diagonal matrix
using DiagonalMatrixXd = Eigen::DiagonalMatrix<double, Eigen::Dynamic>;
/// @brief A dynamic size diagonal matrix with a fixed maximum size of 6×6
using DiagonalMatrixMax6d = Eigen::DiagonalMatrix<double, Eigen::Dynamic, 6>;

/// @brief A dynamic size array with a fixed maximum size of 2×1
template <typename T>
using ArrayMax2 = Eigen::Array<T, Eigen::Dynamic, 1, Eigen::ColMajor, 2, 1>;
/// @brief A dynamic size array with a fixed maximum size of 2×1
template <typename T>
using ArrayMax3 = Eigen::Array<T, Eigen::Dynamic, 1, Eigen::ColMajor, 3, 1>;
/// @brief A dynamic size array with a fixed maximum size of 4×1
template <typename T>
using ArrayMax4 = Eigen::Array<T, Eigen::Dynamic, 1, Eigen::ColMajor, 4, 1>;

/// @brief A dynamic size array with a fixed maximum size of 2×1
using ArrayMax2d = ArrayMax2<double>;
/// @brief A dynamic size array with a fixed maximum size of 3×1
using ArrayMax3d = ArrayMax3<double>;
/// @brief A dynamic size array with a fixed maximum size of 3×1
using ArrayMax3i = ArrayMax3<int>;
/// @brief A dynamic size array with a fixed maximum size of 4×1
using ArrayMax4d = ArrayMax4<double>;
/// @brief A dynamic size array with a fixed maximum size of 4×1
using ArrayMax4i = ArrayMax4<int>;

template <int DIM>
using GradientType = std::tuple<double, Eigen::Vector<double, DIM>>;
template <int DIM>
using HessianType = std::
    tuple<double, Eigen::Vector<double, DIM>, Eigen::Matrix<double, DIM, DIM>>;

/**@}*/

/// @brief Compile-time dimension of an Eigen vector expression, or
/// `Eigen::Dynamic` if it is not known until run time.
///
/// Handles row vectors (e.g. `V.row(i)`) as well as column vectors.
template <typename Derived>
inline constexpr int dim_v =
    Derived::RowsAtCompileTime == 1 ? int(Derived::ColsAtCompileTime)
                                    : int(Derived::RowsAtCompileTime);

/// @brief Call `f` with the dimension of a vector as a compile-time constant.
///
/// Calls `f(std::integral_constant<int, DIM>())` with DIM equal to 2 or 3. The
/// dimension comes from the type when it is known, and from `p.size()` at run
/// time otherwise, so `f` is instantiated for both dimensions in that case.
///
/// @param p A vector (or row) whose dimension selects DIM.
/// @param f Callable taking a `std::integral_constant<int, DIM>`.
/// @return What `f` returns, which must be the same type for both dimensions.
template <typename Derived, typename F>
IPC_TOOLKIT_HOST_DEVICE auto
with_dim(const Eigen::MatrixBase<Derived>& p, F&& f)
{
    if constexpr (dim_v<Derived> == 2 || dim_v<Derived> == 3) {
        return f(std::integral_constant<int, dim_v<Derived>>());
    } else if (p.size() == 2) {
        return f(std::integral_constant<int, 2>());
    } else {
        assert(p.size() == 3);
        return f(std::integral_constant<int, 3>());
    }
}

/// @brief Matrix projection onto positive definite cone
/// @param A Symmetric matrix to project
/// @param eps Minimum eigenvalue threshold
/// @return Projected matrix
template <
    typename Scalar,
    int ROWS,
    int COLS,
    int OPTIONS,
    int MAX_ROWS,
    int MAX_COLS>
Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS> project_to_pd(
    const Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS>& A,
    double eps = 1e-8);

/// @brief Enumeration of implemented PSD projection methods
enum class PSDProjectionMethod : uint8_t {
    NONE,  ///< No PSD projection
    CLAMP, ///< Clamp negative eigenvalues to zero
    ABS    ///< Flip negative eigenvalues to positive
};

/// @brief Check whether a symmetric matrix is positive definite.
/// @note Only the lower triangle of A is read.
/// @param A Symmetric matrix to check
/// @return True if A is positive definite
template <typename Derived>
IPC_TOOLKIT_HOST_DEVICE bool
is_positive_definite(const Eigen::MatrixBase<Derived>& A);

/// @brief Matrix projection onto positive semi-definite cone, in place
/// @note Callable from device code for fixed-size matrices.
/// @param[in,out] A Symmetric matrix to project
/// @param[in] method PSD projection method
/// @return True if A had a negative eigenvalue and was modified
template <typename Derived>
IPC_TOOLKIT_HOST_DEVICE bool project_to_psd_in_place(
    Eigen::MatrixBase<Derived>& A,
    const PSDProjectionMethod method = PSDProjectionMethod::CLAMP);

/// @brief Matrix projection onto positive semi-definite cone
/// @param A Symmetric matrix to project
/// @param method PSD projection method
/// @return Projected matrix
template <
    typename Scalar,
    int ROWS,
    int COLS,
    int OPTIONS,
    int MAX_ROWS,
    int MAX_COLS>
Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS> project_to_psd(
    const Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS>& A,
    const PSDProjectionMethod method = PSDProjectionMethod::CLAMP);

/// @brief Convert a 2D or 3D vector to a 3D vector.
/// @param v Vector to convert, can be 2D or 3D.
/// @return Converted 3D vector. If 2D, the z-component is set to 0.
inline Eigen::Array3d to_3D(Eigen::ConstRef<ArrayMax3d> v)
{
    assert(v.size() == 2 || v.size() == 3);
    return v.size() == 2 ? Eigen::Array3d(v.x(), v.y(), 0) : v.head<3>();
}

// TODO: Change return type to Eigen::MatrixX3f
inline Eigen::MatrixXf to_X3f(Eigen::ConstRef<Eigen::MatrixXd> vertices)
{
    Eigen::MatrixXf vertices_3f(vertices.rows(), 3);
    vertices_3f.leftCols(vertices.cols()) = vertices.cast<float>();
    if (vertices.cols() < 3) {
        vertices_3f.rightCols(3 - vertices.cols()).setZero();
    }
    return vertices_3f;
}

// TODO: Change return type to Eigen::MatrixX3d
inline Eigen::MatrixXd to_X3d(Eigen::ConstRef<Eigen::MatrixXd> vertices)
{
    Eigen::MatrixXd vertices_3d(vertices.rows(), 3);
    vertices_3d.leftCols(vertices.cols()) = vertices;
    if (vertices.cols() < 3) {
        vertices_3d.rightCols(3 - vertices.cols()).setZero();
    }
    return vertices_3d;
}

/// Eigen IO Format to format vectors like vertex rows in an OBJ file.
static const Eigen::IOFormat OBJ_VERTEX_FORMAT = Eigen::IOFormat(
    Eigen::FullPrecision, Eigen::DontAlignCols, " ", "", "v ", "\n", "", "");

} // namespace ipc

// The current head of the Eigen library moved all into the indexing namespace.
#if EIGEN_VERSION_AT_LEAST(3, 4, 90)
namespace Eigen {
// Move all back to the root namespace for compatibility with older versions
static const auto all = indexing::all;   // NOLINT
static const auto last = indexing::last; // NOLINT
} // namespace Eigen
#endif

#include "eigen_ext.tpp"
