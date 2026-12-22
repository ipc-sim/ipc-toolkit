#include "gcp_collision.tpp"

namespace ipc {

// clang-format off
template <> CollisionType GCPCollisionTemplate<Point2, Point2>::type() const { return CollisionType::VERTEX_VERTEX; }
template <> CollisionType GCPCollisionTemplate<Point3, Point3>::type() const { return CollisionType::VERTEX_VERTEX; }
template <> CollisionType GCPCollisionTemplate<Edge2, Point2>::type() const { return CollisionType::EDGE_VERTEX; }
template <> CollisionType GCPCollisionTemplate<Edge3, Point3>::type() const { return CollisionType::EDGE_VERTEX; }
template <> CollisionType GCPCollisionTemplate<Face, Point3>::type() const { return CollisionType::FACE_VERTEX; }
template <> CollisionType GCPCollisionTemplate<Edge3, Edge3>::type() const { return CollisionType::EDGE_EDGE; }
// clang-format on

// clang-format off
template <> std::string GCPCollisionTemplate<Point2, Point2>::name() const { return "vert-vert"; }
template <> std::string GCPCollisionTemplate<Point3, Point3>::name() const { return "vert-vert"; }
template <> std::string GCPCollisionTemplate<Edge2, Point2>::name() const { return "edge-vert"; }
template <> std::string GCPCollisionTemplate<Edge3, Point3>::name() const { return "edge-vert"; }
template <> std::string GCPCollisionTemplate<Face, Point3>::name() const { return "face-vert"; }
template <> std::string GCPCollisionTemplate<Edge3, Edge3>::name() const { return "edge-edge"; }
// clang-format on

Eigen::VectorXd GCPCollision::dof(Eigen::ConstRef<Eigen::MatrixXd> X) const
{
    const int DIM = X.cols();
    Eigen::VectorXd x(num_vertices() * DIM);
    if (DIM == 2) {
        for (int i = 0; i < num_vertices(); i++) {
            x.segment<2>(i * 2) = X.row(m_vertex_ids[i]);
        }
    } else if (DIM == 3) {
        for (int i = 0; i < num_vertices(); i++) {
            x.segment<3>(i * 3) = X.row(m_vertex_ids[i]);
        }
    } else {
        log_and_throw_error("Invalid dimension!");
    }
    return x;
}

// Primitive pair order cannot change. The face-vertex, edge-edge, and 3D
// edge-vertex pairs are instantiated in their own files.
template class GCPCollisionTemplate<Edge2, Point2>;
template class GCPCollisionTemplate<Point2, Point2>;
template class GCPCollisionTemplate<Point3, Point3>;

} // namespace ipc
