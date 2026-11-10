#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <ipc/candidates/candidates.hpp>
#include <ipc/candidates/edge_face.hpp>
#include <ipc/candidates/face_face.hpp>
#include <ipc/candidates/plane_vertex.hpp>
#include <ipc/math/constants.hpp>

#include <algorithm>

using namespace ipc;

TEST_CASE("Candidates", "[candidates]")
{
    Candidates candidates;
    candidates.vv_candidates = { { 0, 1 }, { 2, 3 } };
    candidates.ev_candidates = { { 3, 4 }, { 5, 6 } };
    candidates.ee_candidates = { { 6, 7 }, { 8, 9 } };
    candidates.fv_candidates = { { 10, 11 }, { 12, 13 } };
    candidates.pv_candidates.emplace_back(
        Eigen::Hyperplane<double, 3>(Eigen::Vector3d::UnitY(), 0), 14);
    candidates.pv_candidates.emplace_back(
        Eigen::Hyperplane<double, 3>(Eigen::Vector3d::UnitY(), 0), 15);

    CHECK(candidates.size() == 10);

    CHECK(
        dynamic_cast<VertexVertexCandidate&>(candidates[0])
        == candidates.vv_candidates[0]);
    CHECK(
        dynamic_cast<EdgeVertexCandidate&>(candidates[2])
        == candidates.ev_candidates[0]);
    CHECK(
        dynamic_cast<EdgeEdgeCandidate&>(candidates[4])
        == candidates.ee_candidates[0]);
    CHECK(
        dynamic_cast<FaceVertexCandidate&>(candidates[6])
        == candidates.fv_candidates[0]);
    CHECK(&(candidates[8]) == &(candidates.pv_candidates[0]));

    CHECK(&(candidates[0]) == &(candidates.vv_candidates[0]));
    CHECK(&(candidates[2]) == &(candidates.ev_candidates[0]));
    CHECK(&(candidates[4]) == &(candidates.ee_candidates[0]));
    CHECK(&(candidates[6]) == &(candidates.fv_candidates[0]));
    CHECK(&(candidates[8]) == &(candidates.pv_candidates[0]));

    try {
        candidates[candidates.size()];
        FAIL("Should have thrown an exception");
    } catch (const std::out_of_range& e) {
        SUCCEED("Exception thrown");
        CHECK(e.what() == std::string("Candidate index is out of range!"));
    } catch (...) {
        FAIL("Uknown exception thrown");
    }

    const Candidates& const_candidates = candidates;
    CHECK(
        const_candidates[0].as<VertexVertexCandidate>()
        == candidates.vv_candidates[0]);
    CHECK(
        const_candidates[2].as<EdgeVertexCandidate>()
        == candidates.ev_candidates[0]);
    CHECK(
        const_candidates[4].as<EdgeEdgeCandidate>()
        == candidates.ee_candidates[0]);
    CHECK(
        const_candidates[6].as<FaceVertexCandidate>()
        == candidates.fv_candidates[0]);
    CHECK(
        const_candidates[8].as<PlaneVertexCandidate>()
        == candidates.pv_candidates[0]);

    CHECK(&(const_candidates[0]) == &(candidates.vv_candidates[0]));
    CHECK(&(const_candidates[2]) == &(candidates.ev_candidates[0]));
    CHECK(&(const_candidates[4]) == &(candidates.ee_candidates[0]));
    CHECK(&(const_candidates[6]) == &(candidates.fv_candidates[0]));
    CHECK(&(const_candidates[8]) == &(candidates.pv_candidates[0]));

    try {
        const_candidates[candidates.size()];
        FAIL("Should have thrown an exception");
    } catch (const std::out_of_range& e) {
        SUCCEED("Exception thrown");
        CHECK(e.what() == std::string("Candidate index is out of range!"));
    } catch (...) {
        FAIL("Uknown exception thrown");
    }
}

TEST_CASE("Vertex-Vertex Candidate", "[candidates][vertex-vertex]")
{
    CHECK(VertexVertexCandidate(0, 1) == VertexVertexCandidate(0, 1));
    CHECK(VertexVertexCandidate(0, 1) == VertexVertexCandidate(1, 0));
    CHECK(VertexVertexCandidate(0, 1) != VertexVertexCandidate(0, 2));
    CHECK(VertexVertexCandidate(0, 1) != VertexVertexCandidate(2, 0));
    CHECK(VertexVertexCandidate(0, 1) < VertexVertexCandidate(0, 2));
    CHECK(VertexVertexCandidate(0, 1) < VertexVertexCandidate(2, 0));
    CHECK(!(VertexVertexCandidate(1, 1) < VertexVertexCandidate(0, 2)));
}

TEST_CASE("Edge-Vertex Candidate", "[candidates][edge-vertex]")
{
    CHECK(EdgeVertexCandidate(0, 1) == EdgeVertexCandidate(0, 1));
    CHECK(EdgeVertexCandidate(0, 1) != EdgeVertexCandidate(1, 0));
    CHECK(EdgeVertexCandidate(0, 1) != EdgeVertexCandidate(0, 2));
    CHECK(EdgeVertexCandidate(0, 1) != EdgeVertexCandidate(2, 0));
    CHECK(EdgeVertexCandidate(0, 1) < EdgeVertexCandidate(0, 2));
    CHECK(EdgeVertexCandidate(0, 1) < EdgeVertexCandidate(2, 0));
    CHECK(!(EdgeVertexCandidate(1, 1) < EdgeVertexCandidate(0, 2)));
}

TEST_CASE("Edge-Edge Candidate", "[candidates][edge-edge]")
{
    CHECK(EdgeEdgeCandidate(0, 1) == EdgeEdgeCandidate(0, 1));
    CHECK(EdgeEdgeCandidate(0, 1) == EdgeEdgeCandidate(1, 0));
    CHECK(EdgeEdgeCandidate(0, 1) != EdgeEdgeCandidate(0, 2));
    CHECK(EdgeEdgeCandidate(0, 1) != EdgeEdgeCandidate(2, 0));
    CHECK(EdgeEdgeCandidate(0, 1) < EdgeEdgeCandidate(0, 2));
    CHECK(EdgeEdgeCandidate(0, 1) < EdgeEdgeCandidate(2, 0));
    CHECK(!(EdgeEdgeCandidate(1, 1) < EdgeEdgeCandidate(0, 2)));
}

TEST_CASE("Face-Vertex Candidate", "[candidates][face-vertex]")
{
    CHECK(FaceVertexCandidate(0, 1) == FaceVertexCandidate(0, 1));
    CHECK(FaceVertexCandidate(0, 1) != FaceVertexCandidate(1, 0));
    CHECK(FaceVertexCandidate(0, 1) != FaceVertexCandidate(0, 2));
    CHECK(FaceVertexCandidate(0, 1) != FaceVertexCandidate(2, 0));
    CHECK(FaceVertexCandidate(0, 1) < FaceVertexCandidate(0, 2));
    CHECK(FaceVertexCandidate(0, 1) < FaceVertexCandidate(2, 0));
    CHECK(!(FaceVertexCandidate(1, 1) < FaceVertexCandidate(0, 2)));
}

TEST_CASE("Edge-Face Candidate", "[candidates][edge-face]")
{
    CHECK(EdgeFaceCandidate(0, 1) == EdgeFaceCandidate(0, 1));
    CHECK(EdgeFaceCandidate(0, 1) != EdgeFaceCandidate(1, 0));
    CHECK(EdgeFaceCandidate(0, 1) != EdgeFaceCandidate(0, 2));
    CHECK(EdgeFaceCandidate(0, 1) != EdgeFaceCandidate(2, 0));
    CHECK(EdgeFaceCandidate(0, 1) < EdgeFaceCandidate(0, 2));
    CHECK(EdgeFaceCandidate(0, 1) < EdgeFaceCandidate(2, 0));
    CHECK(!(EdgeFaceCandidate(1, 1) < EdgeFaceCandidate(0, 2)));
}

TEST_CASE("Face-Face Candidate", "[candidates][face-face]")
{
    CHECK(FaceFaceCandidate(0, 1) == FaceFaceCandidate(0, 1));
    CHECK(FaceFaceCandidate(0, 1) == FaceFaceCandidate(1, 0));
    CHECK(FaceFaceCandidate(0, 1) != FaceFaceCandidate(0, 2));
    CHECK(FaceFaceCandidate(0, 1) != FaceFaceCandidate(2, 0));
    CHECK(FaceFaceCandidate(0, 1) < FaceFaceCandidate(0, 2));
    CHECK(FaceFaceCandidate(0, 1) < FaceFaceCandidate(2, 0));
    CHECK(!(FaceFaceCandidate(1, 1) < FaceFaceCandidate(0, 2)));
}

TEST_CASE("Plane-Vertex Candidate", "[candidates][plane-vertex]")
{
    Eigen::Hyperplane<double, 3> plane(Eigen::Vector3d::UnitY(), 0);
    CHECK(PlaneVertexCandidate(plane, 1) == PlaneVertexCandidate(plane, 1));
    CHECK(PlaneVertexCandidate(plane, 1) != PlaneVertexCandidate(plane, 2));
    CHECK(PlaneVertexCandidate(plane, 1) < PlaneVertexCandidate(plane, 2));
    CHECK(!(PlaneVertexCandidate(plane, 2) < PlaneVertexCandidate(plane, 1)));
}

// A segment followed by three loose points. The loose points are the mesh's
// codimensional vertices, and because the segment's vertices come first, a
// loose point's position among the codimensional vertices differs from its
// vertex id.
TEST_CASE(
    "Collision filter applies to codimensional vertices by mesh vertex id",
    "[candidates][codim][filter]")
{
    const int dim = GENERATE(2, 3);
    const bool continuous = GENERATE(false, true);
    CAPTURE(dim, continuous);

    Eigen::MatrixXd V = Eigen::MatrixXd::Zero(5, dim);
    V.row(0)(0) = -1; // segment from (-1, 0) to (1, 0)
    V.row(1)(0) = 1;
    V.row(2)(1) = 0.10; // loose points clustered just above its middle
    V.row(3)(1) = 0.11;
    V.row(4)(1) = 0.12;
    Eigen::MatrixXi E(1, 2);
    E << 0, 1;
    CollisionMesh mesh(V, E, Eigen::MatrixXi(0, 3));
    REQUIRE(mesh.num_codim_vertices() == 3);

    const auto build = [&]() {
        Candidates candidates;
        if (continuous) {
            candidates.build(mesh, V, V, /*inflation_radius=*/0.5);
        } else {
            candidates.build(mesh, V, /*inflation_radius=*/0.5);
        }
        return candidates;
    };
    const auto has_vv = [](const Candidates& candidates, index_t a, index_t b) {
        return std::any_of(
            candidates.vv_candidates.begin(), candidates.vv_candidates.end(),
            [&](const VertexVertexCandidate& c) {
                return (c.vertex0_id == a && c.vertex1_id == b)
                    || (c.vertex0_id == b && c.vertex1_id == a);
            });
    };
    const auto has_ev = [](const Candidates& candidates, index_t e, index_t v) {
        return std::any_of(
            candidates.ev_candidates.begin(), candidates.ev_candidates.end(),
            [&](const EdgeVertexCandidate& c) {
                return c.edge_id == e && c.vertex_id == v;
            });
    };

    SECTION("Loose points that may not touch each other")
    {
        mesh.can_collide = [](size_t vi, size_t vj) {
            return vi < 2 || vj < 2;
        };
        const Candidates candidates = build();
        CHECK(candidates.vv_candidates.empty());
        // The segment still sees every loose point.
        CHECK(has_ev(candidates, 0, 2));
        CHECK(has_ev(candidates, 0, 3));
        CHECK(has_ev(candidates, 0, 4));
    }

    SECTION("One blocked pair of loose points")
    {
        mesh.can_collide = [](size_t vi, size_t vj) {
            return std::minmax(vi, vj) != std::minmax<size_t>(3, 4);
        };
        const Candidates candidates = build();
        CHECK(has_vv(candidates, 2, 3));
        CHECK(has_vv(candidates, 2, 4));
        CHECK_FALSE(has_vv(candidates, 3, 4));
    }

    SECTION("One loose point that may not touch the segment")
    {
        mesh.can_collide = [](size_t vi, size_t vj) {
            return !(std::max(vi, vj) == 4 && std::min(vi, vj) < 2);
        };
        const Candidates candidates = build();
        CHECK(has_ev(candidates, 0, 2));
        CHECK(has_ev(candidates, 0, 3));
        CHECK_FALSE(has_ev(candidates, 0, 4));
    }
}
