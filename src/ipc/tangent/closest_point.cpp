#include "closest_point.tpp"

// The edge-edge and point-triangle Hessians each have their own file.
#define INSTANTIATE(T)                                                         \
    template void point_edge_closest_point_2D_hessian<T>(                      \
        T, T, T, T, T, T, T[36]);                                              \
    template void point_edge_closest_point_3D_hessian<T>(                      \
        T, T, T, T, T, T, T, T, T, T[81]);                                     \
    template void edge_edge_closest_point_jacobian<T>(                         \
        T, T, T, T, T, T, T, T, T, T, T, T, T[24]);                            \
    template void point_triangle_closest_point_jacobian<T>(                    \
        T, T, T, T, T, T, T, T, T, T, T, T, T[24])
IPC_CLOSEST_POINT_INSTANTIATE(INSTANTIATE)
#undef INSTANTIATE
