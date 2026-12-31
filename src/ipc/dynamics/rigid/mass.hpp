#pragma once

#include <ipc/utils/eigen_ext.hpp>

#include <Eigen/Core>
#include <Eigen/Sparse>

namespace ipc::rigid {

/// @brief Assumed thickness (in scene units, so 1 mm for meters) of a triangle
/// mesh that encloses no volume, which we treat as a shell.
inline constexpr double SHELL_THICKNESS = 1e-3;

/// @brief Compute the total mass, center of mass, and moment of inertia
/// @note Convention: in 3D the returned inertia is the classical inertia
/// tensor about the center of mass; in 2D it is the full 2×2 second moment
/// ∫ρ x̄x̄ᵀ about the center of mass (the scalar moment about z is its
/// trace).
/// @param vertices Vertices of the mesh
/// @param facets Facets (2D: edges; 3D: triangles; edge networks and point
/// clouds get lumped masses) of the mesh
/// @param density Uniform mass density of the body. A triangle mesh that is open
/// or has no volume is treated as a shell of thickness SHELL_THICKNESS.
/// @param total_mass Total mass of the mesh
/// @param center_of_mass Center of mass of the mesh
/// @param moment_of_inertia Moment of inertia of the mesh
void compute_mass_properties(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> facets,
    const double density,
    double& total_mass,
    VectorMax3d& center_of_mass,
    MatrixMax3d& moment_of_inertia);

/// @brief Construct the sparse mass matrix for the given mesh (V, E).
/// @param vertices Vertices of the mesh
/// @param facets Facets (2D: edges; 3D: triangles) of the mesh
/// @param mass_matrix Sparse mass matrix of the mesh
void construct_mass_matrix(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> facets,
    Eigen::SparseMatrix<double>& mass_matrix);

} // namespace ipc::rigid
