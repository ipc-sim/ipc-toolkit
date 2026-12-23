#include "closest_point.tpp"

#define INSTANTIATE(T)                                                         \
    template void point_triangle_closest_point_hessian_0<T>(                   \
        T, T, T, T, T, T, T, T, T, T, T, T, T[144])
IPC_CLOSEST_POINT_INSTANTIATE(INSTANTIATE)
#undef INSTANTIATE
