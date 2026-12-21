#include "closest_point.tpp"

#define INSTANTIATE(T)                                                         \
    template void edge_edge_closest_point_hessian_b<T>(                        \
        T, T, T, T, T, T, T, T, T, T, T, T, T[144])
IPC_CLOSEST_POINT_INSTANTIATE(INSTANTIATE)
#undef INSTANTIATE
