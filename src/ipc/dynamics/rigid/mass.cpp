#include "mass.hpp"

#include <ipc/utils/logger.hpp>

#include <igl/massmatrix.h>
#include <igl/remove_duplicate_vertices.h>

#include <algorithm>
#include <map>

namespace ipc::rigid {

namespace {

    /// Lumped-mass properties: edge-Voronoi masses when edges are given,
    /// triangle-Voronoi masses when faces are given, unit mass per point
    /// otherwise.
    ///
    /// In 2D the returned inertia is the full 2x2 second moment
    /// ∫ρ x̄x̄ᵀ about the center of mass (the scalar moment about z is its
    /// trace). In 3D it is the classical inertia tensor Σ mᵢ (‖r‖² I − r rᵀ)
    /// about the center of mass.
    void compute_mass_properties_lumped(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> facets,
        const double density,
        double& total_mass,
        VectorMax3d& center,
        MatrixMax3d& inertia)
    {
        assert(vertices.size() > 0);
        const int dim = vertices.cols();

        Eigen::VectorXd masses;
        if (facets.rows() > 0) {
            Eigen::SparseMatrix<double> mass_matrix;
            construct_mass_matrix(vertices, facets, mass_matrix);
            masses = mass_matrix.diagonal();
        } else {
            // Point cloud: unit mass per point.
            masses = Eigen::VectorXd::Ones(vertices.rows());
        }

        total_mass = masses.sum();
        if (total_mass == 0) {
            center.setZero(dim);
        } else {
            center =
                (masses.asDiagonal() * vertices).colwise().sum() / total_mass;
        }

        inertia.setZero(dim, dim);
        for (long i = 0; i < vertices.rows(); i++) {
            const VectorMax3d r = vertices.row(i).transpose() - center;
            if (dim == 2) {
                // Second moment Σ mᵢ r rᵀ
                inertia += masses(i) * r * r.transpose();
            } else {
                // Classical tensor Σ mᵢ (‖r‖² I − r rᵀ)
                inertia += masses(i)
                    * (r.squaredNorm() * Eigen::Matrix3d::Identity()
                       - r * r.transpose());
            }
        }

        // Total mass above is the length of the edges or the area of the
        // faces, so we need to multiply by the density to get the total mass in
        // the correct units.
        total_mass *= density;
        // Same for the inertia.
        inertia *= density;
    }

    /// @brief Does every edge have as many faces going one way as the other?
    ///
    /// We need this because the volume integrals are meaningless otherwise. We
    /// merge coincident vertices first, since file formats like glTF duplicate
    /// them along sharp edges and texture seams.
    bool is_closed(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> faces)
    {
        const double diagonal =
            (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
                .norm();
        Eigen::MatrixXd unique_vertices;
        Eigen::VectorXi unique_to_vertex, vertex_to_unique;
        igl::remove_duplicate_vertices(
            Eigen::MatrixXd(vertices), 1e-8 * diagonal, unique_vertices,
            unique_to_vertex, vertex_to_unique);

        std::map<std::pair<int, int>, int> balance;
        for (long i = 0; i < faces.rows(); i++) {
            for (int j = 0; j < 3; j++) {
                const int a = vertex_to_unique(faces(i, j));
                const int b = vertex_to_unique(faces(i, (j + 1) % 3));
                if (a != b) {
                    balance[std::minmax(a, b)] += a < b ? 1 : -1;
                }
            }
        }
        return std::all_of(balance.begin(), balance.end(), [](const auto& e) {
            return e.second == 0;
        });
    }

    // Based on ChTriangleMeshConnected.cpp::ComputeMassProperties from Chrono:
    // Copyright (c) 2016, Project Chrono Development Team
    // All rights reserved.
    // https://github.com/projectchrono/chrono/blob/main/LICENSE
    //
    // This requires the mesh to be closed, watertight, with proper triangle
    // orientation.
    bool compute_mass_properties_3D(
        Eigen::ConstRef<Eigen::MatrixXd> vertices,
        Eigen::ConstRef<Eigen::MatrixXi> faces,
        const double density,
        double& total_mass,
        VectorMax3d& center,
        MatrixMax3d& inertia)
    {
        assert(vertices.cols() == 3);
        assert(faces.rows() > 0 && faces.cols() == 3);

        // order:  1, x, y, z, x^2, y^2, z^2, xy, yz, zx
        std::array<double, 10> integral {};

        for (int i = 0; i < faces.rows(); i++) {
            // Get vertices of triangle i.
            const Eigen::Vector3d& v0 = vertices.row(faces(i, 0));
            const Eigen::Vector3d& v1 = vertices.row(faces(i, 1));
            const Eigen::Vector3d& v2 = vertices.row(faces(i, 2));

            // Get cross product of edges and normal vector.
            const Eigen::Vector3d& V1mV0 = v1 - v0;
            const Eigen::Vector3d& V2mV0 = v2 - v0;
            const Eigen::Vector3d& N = V1mV0.cross(V2mV0);

            // Compute integral terms.
            double tmp0, tmp1, tmp2;
            double f1x, f2x, f3x, g0x, g1x, g2x;
            tmp0 = v0.x() + v1.x();
            f1x = tmp0 + v2.x();
            tmp1 = v0.x() * v0.x();
            tmp2 = tmp1 + v1.x() * tmp0;
            f2x = tmp2 + v2.x() * f1x;
            f3x = v0.x() * tmp1 + v1.x() * tmp2 + v2.x() * f2x;
            g0x = f2x + v0.x() * (f1x + v0.x());
            g1x = f2x + v1.x() * (f1x + v1.x());
            g2x = f2x + v2.x() * (f1x + v2.x());

            double f1y, f2y, f3y, g0y, g1y, g2y;
            tmp0 = v0.y() + v1.y();
            f1y = tmp0 + v2.y();
            tmp1 = v0.y() * v0.y();
            tmp2 = tmp1 + v1.y() * tmp0;
            f2y = tmp2 + v2.y() * f1y;
            f3y = v0.y() * tmp1 + v1.y() * tmp2 + v2.y() * f2y;
            g0y = f2y + v0.y() * (f1y + v0.y());
            g1y = f2y + v1.y() * (f1y + v1.y());
            g2y = f2y + v2.y() * (f1y + v2.y());

            double f1z, f2z, f3z, g0z, g1z, g2z;
            tmp0 = v0.z() + v1.z();
            f1z = tmp0 + v2.z();
            tmp1 = v0.z() * v0.z();
            tmp2 = tmp1 + v1.z() * tmp0;
            f2z = tmp2 + v2.z() * f1z;
            f3z = v0.z() * tmp1 + v1.z() * tmp2 + v2.z() * f2z;
            g0z = f2z + v0.z() * (f1z + v0.z());
            g1z = f2z + v1.z() * (f1z + v1.z());
            g2z = f2z + v2.z() * (f1z + v2.z());

            // Update integrals.
            integral[0] += N.x() * f1x;
            integral[1] += N.x() * f2x;
            integral[2] += N.y() * f2y;
            integral[3] += N.z() * f2z;
            integral[4] += N.x() * f3x;
            integral[5] += N.y() * f3y;
            integral[6] += N.z() * f3z;
            integral[7] += N.x() * (v0.y() * g0x + v1.y() * g1x + v2.y() * g2x);
            integral[8] += N.y() * (v0.z() * g0y + v1.z() * g1y + v2.z() * g2y);
            integral[9] += N.z() * (v0.x() * g0z + v1.x() * g1z + v2.x() * g2z);
        }

        constexpr double inv_6 = 1.0 / 6.0;
        constexpr double inv_24 = 1.0 / 24.0;
        constexpr double inv_60 = 1.0 / 60.0;
        constexpr double inv_120 = 1.0 / 120.0;
        integral[0] *= inv_6;
        integral[1] *= inv_24;
        integral[2] *= inv_24;
        integral[3] *= inv_24;
        integral[4] *= inv_60;
        integral[5] *= inv_60;
        integral[6] *= inv_60;
        integral[7] *= inv_120;
        integral[8] *= inv_120;
        integral[9] *= inv_120;

        // An inside-out mesh flips the sign of every integral, so we flip them
        // back.
        if (integral[0] < 0) {
            for (double& value : integral) {
                value = -value;
            }
        }

        // total_mass
        total_mass = integral[0];
        const double diagonal =
            (vertices.colwise().maxCoeff() - vertices.colwise().minCoeff())
                .norm();
        // A closed but flat mesh (e.g., a two-sided sheet) has no volume.
        if (!std::isfinite(total_mass)
            || total_mass <= 1e-12 * diagonal * diagonal * diagonal) {
            return false;
        }

        // center of mass
        center =
            Eigen::Vector3d(integral[1], integral[2], integral[3]) / total_mass;

        // inertia relative to world origin
        inertia.resize(3, 3);
        inertia(0, 0) = integral[5] + integral[6];
        inertia(0, 1) = -integral[7];
        inertia(0, 2) = -integral[9];
        inertia(1, 0) = inertia(0, 1);
        inertia(1, 1) = integral[4] + integral[6];
        inertia(1, 2) = -integral[8];
        inertia(2, 0) = inertia(0, 2);
        inertia(2, 1) = inertia(1, 2);
        inertia(2, 2) = integral[4] + integral[5];

        // inertia relative to center of mass
        inertia(0, 0) -=
            total_mass * (center.y() * center.y() + center.z() * center.z());
        inertia(0, 1) += total_mass * center.x() * center.y();
        inertia(0, 2) += total_mass * center.z() * center.x();
        inertia(1, 0) = inertia(0, 1);
        inertia(1, 1) -=
            total_mass * (center.z() * center.z() + center.x() * center.x());
        inertia(1, 2) += total_mass * center.y() * center.z();
        inertia(2, 0) = inertia(0, 2);
        inertia(2, 1) = inertia(1, 2);
        inertia(2, 2) -=
            total_mass * (center.x() * center.x() + center.y() * center.y());

        // Total mass above is the volume of the mesh, so we need to multiply by
        // the density to get the total mass in the correct units.
        total_mass *= density;
        // Same for the inertia.
        inertia *= density;

        return true;
    }

} // namespace

void compute_mass_properties(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> facets,
    const double density,
    double& total_mass,
    VectorMax3d& center,
    MatrixMax3d& inertia)
{
    assert(facets.cols() <= 3);
    if (vertices.cols() == 2 || facets.size() == 0 || facets.cols() != 3) {
        // 2D meshes (facets = edges), 3D edge meshes, and point clouds.
        if (facets.cols() == 2) {
            compute_mass_properties_lumped(
                vertices, facets, density, total_mass, center, inertia);
        } else {
            compute_mass_properties_lumped(
                vertices, Eigen::MatrixXi(0, 2), density, total_mass, center,
                inertia);
        }
    } else if (
        !is_closed(vertices, facets)
        || !compute_mass_properties_3D(
            vertices, facets, density, total_mass, center, inertia)) {
        // A surface has no volume, so we treat it as a thin shell. Weighting
        // by area keeps the mass independent of the tessellation.
        logger().warn(
            "mesh is open or has no volume, so we compute its mass as that of "
            "a shell of thickness {}",
            SHELL_THICKNESS);
        compute_mass_properties_lumped(
            vertices, facets, density * SHELL_THICKNESS, total_mass, center,
            inertia);
    }
}

// Construct the sparse mass matrix for the given mesh (V, F).
void construct_mass_matrix(
    Eigen::ConstRef<Eigen::MatrixXd> vertices,
    Eigen::ConstRef<Eigen::MatrixXi> facets,
    Eigen::SparseMatrix<double>& mass_matrix)
{
    if (facets.rows() == 0) {
        // Point cloud: unit mass per point.
        mass_matrix.resize(vertices.rows(), vertices.rows());
        mass_matrix.setIdentity();
    } else if (vertices.cols() == 2 || facets.cols() == 2) {
        assert(facets.cols() == 2);
        Eigen::VectorXd vertex_masses = Eigen::VectorXd::Zero(vertices.rows());
        for (long i = 0; i < facets.rows(); i++) {
            const double edge_length =
                (vertices.row(facets(i, 1)) - vertices.row(facets(i, 0)))
                    .norm();
            // Add Voronoi areas to the vertex weight
            vertex_masses(facets(i, 0)) += edge_length / 2;
            vertex_masses(facets(i, 1)) += edge_length / 2;
        }
        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(vertices.rows());
        for (long i = 0; i < vertices.rows(); i++) {
            triplets.emplace_back(i, i, vertex_masses(i));
        }
        mass_matrix.resize(vertices.rows(), vertices.rows());
        mass_matrix.setFromTriplets(triplets.begin(), triplets.end());
    } else if (facets.cols() == 3) {
        assert(vertices.cols() == 3); // Only use triangles in 3D
        // libigl is precompiled for plain matrices, so we pass copies.
        igl::massmatrix(
            Eigen::MatrixXd(vertices), Eigen::MatrixXi(facets),
            igl::MassMatrixType::MASSMATRIX_TYPE_VORONOI, mass_matrix);
    } else {
        // Probably a point cloud
        mass_matrix.resize(vertices.rows(), vertices.rows());
        mass_matrix.setIdentity();
    }
}

} // namespace ipc::rigid
