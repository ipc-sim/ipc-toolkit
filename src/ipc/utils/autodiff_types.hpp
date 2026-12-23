#pragma once

#include <ipc/config.hpp> // define IPC_TOOLKIT_DEBUG_AUTODIFF
#include <ipc/utils/eigen_ext.hpp>

#include <TinyAD/Scalar.hh>

namespace ipc {

using ScalarBase = TinyAD::ScalarBase;

template <int DIM> using ADGrad = TinyAD::Scalar<DIM, double, false>;
template <int DIM> using ADHessian = TinyAD::Scalar<DIM, double, true>;

template <typename T> struct IsADGrad {
    static constexpr bool value = false; // NOLINT
};
template <int DIM> struct IsADGrad<ADGrad<DIM>> {
    static constexpr bool value = true; // NOLINT
};

template <typename T> struct IsADHessian {
    static constexpr bool value = false; // NOLINT
};
template <int DIM> struct IsADHessian<ADHessian<DIM>> {
    static constexpr bool value = true; // NOLINT
};

} // namespace ipc
