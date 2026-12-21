#pragma once

#include "eigen_ext.hpp"

#include <ipc/utils/logger.hpp>

#include <Eigen/Eigenvalues>

#include <stdexcept> // std::runtime_error

namespace ipc {

// Matrix Projection onto Positive Definite Cone
template <
    typename Scalar,
    int ROWS,
    int COLS,
    int OPTIONS,
    int MAX_ROWS,
    int MAX_COLS>
Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS> project_to_pd(
    const Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS>& A,
    double eps)
{
    assert(eps > 0);
    assert(A.isApprox(A.transpose()) && "A must be symmetric");

    // https://math.stackexchange.com/q/2776803
    Eigen::SelfAdjointEigenSolver<
        Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS>>
        eigensolver(A);
    if (eigensolver.info() != Eigen::Success) {
        log_and_throw_error(
            "unable to project matrix onto positive definite cone");
    }
    // Check if all eigen values are positive.
    // The eigenvalues are sorted in increasing order.
    if (eigensolver.eigenvalues()[0] > 0.0) {
        return A;
    }
    Eigen::DiagonalMatrix<double, Eigen::Dynamic> D(eigensolver.eigenvalues());
    // Save a little time and only project the negative or zero values
    for (int i = 0; i < A.rows(); i++) {
        if (D.diagonal()[i] <= 0.0) {
            D.diagonal()[i] = eps;
        } else {
            break;
        }
    }
    return eigensolver.eigenvectors() * D
        * eigensolver.eigenvectors().transpose();
}

template <typename Derived>
IPC_TOOLKIT_HOST_DEVICE bool
is_positive_definite(const Eigen::MatrixBase<Derived>& A)
{
    // We write out an LDLᵀ factorization because Eigen's LLT is host-only. It
    // also needs no square roots: A is positive definite iff every pivot of D
    // is positive.
    typename Derived::PlainObject LD(A.rows(), A.cols());
    for (int j = 0; j < A.rows(); j++) {
        auto d = A(j, j);
        for (int k = 0; k < j; k++) {
            d -= LD(j, k) * LD(j, k) * LD(k, k);
        }
        if (!(d > 0)) { // Also rejects NaN pivots
            return false;
        }
        LD(j, j) = d;
        for (int i = j + 1; i < A.rows(); i++) {
            auto l = A(i, j);
            for (int k = 0; k < j; k++) {
                l -= LD(i, k) * LD(j, k) * LD(k, k);
            }
            LD(i, j) = l / d;
        }
    }
    return true;
}

template <typename Derived>
IPC_TOOLKIT_HOST_DEVICE bool project_to_psd_in_place(
    Eigen::MatrixBase<Derived>& A, const PSDProjectionMethod method)
{
#ifndef __CUDA_ARCH__
    assert(A.isApprox(A.transpose()) && "A must be symmetric");
#endif

    // Most matrices we project are already positive definite, and factoring
    // one is several times cheaper than an eigensolve, so only the rest pay
    // for the eigensolve.
    if (method == PSDProjectionMethod::NONE || is_positive_definite(A)) {
        return false;
    }

    // https://math.stackexchange.com/q/2776803
    Eigen::SelfAdjointEigenSolver<typename Derived::PlainObject> eigensolver;
    eigensolver.compute(A);
#ifndef __CUDA_ARCH__
    // Device code cannot throw, so on the GPU a failed eigensolve goes
    // unreported.
    if (eigensolver.info() != Eigen::Success) {
        log_and_throw_error(
            "unable to project matrix onto positive semi-definite cone");
    }
#endif

    // The eigenvalues are sorted in increasing order.
    auto D = eigensolver.eigenvalues().eval();
    if (D[0] >= 0) {
        return false;
    }
    for (int i = 0; i < D.size() && D[i] < 0; i++) {
        D[i] = method == PSDProjectionMethod::ABS ? -D[i] : 0;
    }
    A = eigensolver.eigenvectors() * D.asDiagonal()
        * eigensolver.eigenvectors().transpose();
    return true;
}

template <
    typename Scalar,
    int ROWS,
    int COLS,
    int OPTIONS,
    int MAX_ROWS,
    int MAX_COLS>
Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS> project_to_psd(
    const Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS>& A,
    const PSDProjectionMethod method)
{
    Eigen::Matrix<Scalar, ROWS, COLS, OPTIONS, MAX_ROWS, MAX_COLS> A_psd = A;
    project_to_psd_in_place(A_psd, method);
    return A_psd;
}

} // namespace ipc
