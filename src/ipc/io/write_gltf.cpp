#include "write_gltf.hpp"

#include <ipc/dynamics/rigid/rigid_bodies.hpp>
#include <ipc/utils/logger.hpp>

#include <tiny_gltf.h>

#include <array>
#include <limits>
#include <numeric>

namespace ipc::rigid {

bool write_gltf(
    const std::string& filename,
    const RigidBodies& bodies,
    const std::list<std::vector<Pose>>& poses,
    double timestep,
    bool embed_buffers,
    bool write_binary,
    bool prettyPrint)
{
    typedef float Float;
    constexpr int float_component_type = std::is_same<Float, float>::value
        ? TINYGLTF_COMPONENT_TYPE_FLOAT
        : TINYGLTF_COMPONENT_TYPE_DOUBLE;

    using namespace tinygltf;

    if (bodies.dim() != 3 || poses.empty()) {
        logger().error(
            "[GLTF] writing requires 3D bodies and at least one step");
        return false;
    }
    for (const std::vector<Pose>& step : poses) {
        bool valid = step.size() == bodies.num_bodies();
        for (const Pose& pose : step) {
            valid &= pose.position.size() == 3 && pose.rotation.size() == 3;
        }
        if (!valid) {
            logger().error("[GLTF] each step needs one 3D pose per body");
            return false;
        }
    }

    size_t num_bodies = bodies.num_bodies();
    size_t num_planes = bodies.planes.size();
    size_t num_steps = poses.size();

    // Each body's primitive: triangles when it has faces, otherwise its edges
    // as lines, otherwise its vertices as points. glTF forbids empty accessors
    // and buffer views, so a faceless (codimensional) body must still write a
    // non-empty index list.
    std::vector<std::vector<unsigned int>> body_indices(num_bodies);
    std::vector<int> body_modes(num_bodies);
    for (size_t i = 0; i < num_bodies; i++) {
        Eigen::MatrixXi elements;
        if (bodies.body_num_faces(i) > 0) {
            elements = bodies.body_faces(i);
            body_modes[i] = TINYGLTF_MODE_TRIANGLES;
        } else if (bodies.body_num_edges(i) > 0) {
            elements = bodies.body_edges(i);
            body_modes[i] = TINYGLTF_MODE_LINE;
        } else {
            elements = Eigen::VectorXi::LinSpaced(
                bodies.body_num_vertices(i), 0,
                int(bodies.body_num_vertices(i)) - 1);
            body_modes[i] = TINYGLTF_MODE_POINTS;
        }
        // Row-major so each element's indices are contiguous.
        for (int r = 0; r < elements.rows(); r++) {
            for (int c = 0; c < elements.cols(); c++) {
                body_indices[i].push_back(
                    static_cast<unsigned int>(elements(r, c)));
            }
        }
    }

    Model model;
    model.defaultScene = 0;

    model.asset.version = "2.0";
    model.asset.generator = "RigidIPC";

    Scene& scene = model.scenes.emplace_back();
    scene.name = "RigidIPCSimulation";
    scene.nodes.resize(num_bodies + num_planes);
    std::iota(scene.nodes.begin(), scene.nodes.end(), 0);

    model.nodes.resize(num_bodies + num_planes);
    model.animations.resize(1);
    Animation& animation = model.animations[0];
    animation.name = "Simulation";
    animation.channels.resize(2 * num_bodies);
    animation.samplers.resize(2 * num_bodies);
    model.meshes.resize(num_bodies + num_planes);
    // Four accessors per body: vertices, faces, translations, and rotations
    // Plus two accessors per analytic plane: vertices and faces
    model.accessors.resize(4 * num_bodies + 1 + 2 * num_planes);
    {
        Accessor& accessor = model.accessors[2 * num_bodies];
        accessor.name = "Times";
        accessor.bufferView = 2 * num_bodies;
        accessor.componentType = float_component_type;
        accessor.count = num_steps;
        // Time samples are i·Δt for i ∈ [0, num_steps)
        accessor.minValues.push_back(0.0);
        accessor.maxValues.push_back((num_steps - 1) * timestep);
        accessor.type = TINYGLTF_TYPE_SCALAR;
    }

    for (int i = 0; i < num_bodies; i++) {
        Node& node = model.nodes[i];
        node.mesh = i;
        std::string body_name = "Body" + std::to_string(i);
        // We name the node after the body so the name round-trips through
        // read_gltf; the internal accessor/bufferView labels stay indexed.
        node.name = bodies.body_name(i);
        node.translation = { { poses.front()[i].position.x(),
                               poses.front()[i].position.y(),
                               poses.front()[i].position.z() } };
        // The vertices are written in the body (R0) frame and the animation
        // rotates them by pose.quaternion() * R0⁻¹ each frame. We set the
        // node's static rotation to the first frame's value so the initial
        // orientation round-trips through read_gltf, which reads the static
        // node transform rather than the animation.
        const Eigen::Quaternion<double> q0(
            Eigen::Matrix3d(bodies[i].principal_rotation()));
        const Eigen::Quaternion<double> q =
            poses.front()[i].quaternion() * q0.inverse();
        node.rotation = { { q.x(), q.y(), q.z(), q.w() } };

        animation.channels[2 * i + 0].sampler = 2 * i;
        animation.channels[2 * i + 0].target_node = i;
        animation.channels[2 * i + 0].target_path = "translation";
        animation.channels[2 * i + 1].sampler = 2 * i + 1;
        animation.channels[2 * i + 1].target_node = i;
        animation.channels[2 * i + 1].target_path = "rotation";

        animation.samplers[2 * i + 0].input = 2 * num_bodies;
        animation.samplers[2 * i + 0].output = 2 * num_bodies + 2 * i + 1;
        animation.samplers[2 * i + 0].interpolation = "LINEAR";
        animation.samplers[2 * i + 1].input = 2 * num_bodies;
        animation.samplers[2 * i + 1].output = 2 * num_bodies + 2 * i + 2;
        animation.samplers[2 * i + 1].interpolation = "LINEAR";

        Mesh& mesh = model.meshes[i];
        mesh.name = body_name;
        Primitive& primitive = mesh.primitives.emplace_back();
        primitive.attributes["POSITION"] = 2 * i;
        primitive.indices = 2 * i + 1;
        primitive.mode = body_modes[i];

        Accessor* accessor = &model.accessors[2 * i];
        accessor->name = body_name + "Vertices";
        accessor->bufferView = 2 * i;
        accessor->componentType = float_component_type;
        accessor->count = bodies.body_num_vertices(i);
        // The glTF 2.0 spec requires min/max on POSITION accessors. Compute
        // them from the float-cast values actually written to the buffer.
        {
            const Eigen::MatrixXf V =
                (bodies.body_rest_positions(i)
                 * bodies[i].principal_rotation().transpose())
                    .cast<Float>();
            for (int d = 0; d < 3; d++) {
                accessor->minValues.push_back(V.col(d).minCoeff());
                accessor->maxValues.push_back(V.col(d).maxCoeff());
            }
        }
        accessor->type = TINYGLTF_TYPE_VEC3;

        accessor = &model.accessors[2 * i + 1];
        accessor->name = body_name + "Faces";
        accessor->bufferView = 2 * i + 1;
        accessor->componentType = TINYGLTF_COMPONENT_TYPE_UNSIGNED_INT;
        accessor->count = body_indices[i].size();
        accessor->type = TINYGLTF_TYPE_SCALAR;

        accessor = &model.accessors[2 * num_bodies + 2 * i + 1];
        accessor->name = body_name + "Translations";
        accessor->bufferView = 2 * num_bodies + 2 * i + 1;
        accessor->componentType = float_component_type;
        accessor->count = num_steps;
        accessor->type = TINYGLTF_TYPE_VEC3;

        accessor = &model.accessors[2 * num_bodies + 2 * i + 2];
        accessor->name = body_name + "Rotations";
        accessor->bufferView = 2 * num_bodies + 2 * i + 2;
        accessor->componentType = float_component_type;
        accessor->count = num_steps;
        accessor->type = TINYGLTF_TYPE_VEC4;
    }

    // Create meshes, nodes, and accessors for analytic planes
    for (size_t p = 0; p < num_planes; ++p) {
        const auto& plane = bodies.planes[p];
        size_t mesh_index = num_bodies + p;

        Node& node = model.nodes[mesh_index];
        node.mesh = static_cast<int>(mesh_index);
        std::string plane_name = "Plane" + std::to_string(p);
        node.name = plane_name;
        Eigen::Vector3d origin = -plane.offset() * plane.normal();
        node.translation = { { origin.x(), origin.y(), origin.z() } };
        Eigen::Quaternion<double> q = Eigen::Quaternion<double>::Identity();
        node.rotation = { { q.x(), q.y(), q.z(), q.w() } };

        Mesh& mesh = model.meshes[mesh_index];
        mesh.name = plane_name;
        Primitive& primitive = mesh.primitives.emplace_back();
        const int vert_accessor_idx =
            static_cast<int>(4 * num_bodies + 1 + 2 * p);
        const int face_accessor_idx = vert_accessor_idx + 1;
        primitive.attributes["POSITION"] = vert_accessor_idx;
        primitive.indices = face_accessor_idx;
        primitive.mode = TINYGLTF_MODE_TRIANGLES;

        Accessor* accessor = &model.accessors[vert_accessor_idx];
        accessor->name = plane_name + "Vertices";
        accessor->bufferView = 4 * num_bodies + 1 + 2 * p;
        accessor->componentType = float_component_type;
        accessor->count = 4;
        accessor->type = TINYGLTF_TYPE_VEC3;

        accessor = &model.accessors[face_accessor_idx];
        accessor->name = plane_name + "Faces";
        accessor->bufferView = 4 * num_bodies + 1 + 2 * p + 1;
        accessor->componentType = TINYGLTF_COMPONENT_TYPE_UNSIGNED_INT;
        accessor->count = 6;
        accessor->type = TINYGLTF_TYPE_SCALAR;
    }

    ///////////////////////////////////////////////////////////////////////////

    model.bufferViews.resize(4 * num_bodies + 1 + 2 * num_planes);
    size_t byte_offset = 0;
    for (int i = 0; i < num_bodies; i++) {
        std::string body_name = "Body" + std::to_string(i);

        BufferView* buffer_view = &model.bufferViews[2 * i];
        buffer_view->name = body_name + "Vertices";
        buffer_view->buffer = 0;
        buffer_view->byteLength =
            sizeof(Float) * bodies.body_rest_positions(i).size();
        buffer_view->byteOffset = byte_offset;
        byte_offset += buffer_view->byteLength;

        buffer_view = &model.bufferViews[2 * i + 1];
        buffer_view->name = body_name + "Faces";
        buffer_view->buffer = 0;
        buffer_view->byteLength = sizeof(unsigned int) * body_indices[i].size();
        buffer_view->byteOffset = byte_offset;
        byte_offset += buffer_view->byteLength;
    }
    {
        BufferView& buffer_view = model.bufferViews[2 * num_bodies];
        buffer_view.name = "Times";
        buffer_view.buffer = 0;
        buffer_view.byteLength = num_steps * sizeof(Float);
        buffer_view.byteOffset = byte_offset;
        byte_offset += buffer_view.byteLength;
    }
    for (int i = 0; i < num_bodies; i++) {
        std::string body_name = "Body" + std::to_string(i);

        BufferView* buffer_view =
            &model.bufferViews[2 * num_bodies + 2 * i + 1];
        buffer_view->name = body_name + "Translations";
        buffer_view->buffer = 0;
        buffer_view->byteLength = 3 * sizeof(Float) * num_steps;
        buffer_view->byteOffset = byte_offset;
        byte_offset += buffer_view->byteLength;

        buffer_view = &model.bufferViews[2 * num_bodies + 2 * i + 2];
        buffer_view->name = body_name + "Rotations";
        buffer_view->buffer = 0;
        buffer_view->byteLength = 4 * sizeof(Float) * num_steps;
        buffer_view->byteOffset = byte_offset;
        byte_offset += buffer_view->byteLength;
    }

    // Add bufferViews for analytic planes (each plane: 4 vertices, 2 triangles)
    for (size_t p = 0; p < num_planes; ++p) {
        BufferView* buffer_view =
            &model.bufferViews[4 * num_bodies + 1 + 2 * p];
        buffer_view->name = "PlaneVertices" + std::to_string(p);
        buffer_view->buffer = 0;
        buffer_view->byteLength = sizeof(Float) * 3 * 4; // 4 vertices
        buffer_view->byteOffset = byte_offset;
        byte_offset += buffer_view->byteLength;

        buffer_view = &model.bufferViews[4 * num_bodies + 1 + 2 * p + 1];
        buffer_view->name = "PlaneFaces" + std::to_string(p);
        buffer_view->buffer = 0;
        buffer_view->byteLength = sizeof(unsigned int) * 6; // 2 triangles
        buffer_view->byteOffset = byte_offset;
        byte_offset += buffer_view->byteLength;
    }

    ///////////////////////////////////////////////////////////////////////////

    std::vector<unsigned char> byte_data(byte_offset);
    size_t byte_i = 0;
    for (int i = 0; i < num_bodies; i++) {
        // NOTE: Apply the initial rotation to the vertices
        Eigen::MatrixXd V = bodies.body_rest_positions(i)
            * bodies[i].principal_rotation().transpose();
        for (int r = 0; r < V.rows(); r++) {
            for (int c = 0; c < V.cols(); c++) {
                const auto v = static_cast<Float>(V(r, c));
                std::memcpy(&byte_data[byte_i], &v, sizeof(Float));
                byte_i += sizeof(Float);
            }
        }

        for (const unsigned int index : body_indices[i]) {
            std::memcpy(&byte_data[byte_i], &index, sizeof(unsigned int));
            byte_i += sizeof(unsigned int);
        }
    }
    for (int i = 0; i < num_steps; i++) {
        const auto t = static_cast<Float>(i * timestep);
        std::memcpy(&byte_data[byte_i], &t, sizeof(Float));
        byte_i += sizeof(Float);
    }
    for (int i = 0; i < num_bodies; i++) {
        for (const auto& poses_j : poses) {
            Eigen::Vector3d p = poses_j[i].position;
            for (int d = 0; d < p.size(); d++) {
                const auto pd = static_cast<Float>(p[d]);
                std::memcpy(&byte_data[byte_i], &pd, sizeof(Float));
                byte_i += sizeof(Float);
            }
        }

        const Eigen::Quaternion<double> q0(
            Eigen::Matrix3d(bodies[i].principal_rotation()));
        for (const auto& poses_j : poses) {
            // NOTE: Apply the inverse of the initial rotation to the
            // quaternion to get the rotation relative to the input orientation.
            Eigen::Quaternion<double> quat =
                poses_j[i].quaternion() * q0.inverse();
            Eigen::Vector4d q(quat.x(), quat.y(), quat.z(), quat.w());
            for (int d = 0; d < q.size(); d++) {
                const auto qd = static_cast<Float>(q[d]);
                std::memcpy(&byte_data[byte_i], &qd, sizeof(Float));
                byte_i += sizeof(Float);
            }
        }
    }

    // Write analytic plane vertex and face data
    if (num_planes > 0) {
        // Compute scene bounding box (apply initial rotations to body vertices)
        Eigen::Vector3d scene_min =
            Eigen::Vector3d::Constant(std::numeric_limits<double>::infinity());
        Eigen::Vector3d scene_max =
            Eigen::Vector3d::Constant(-std::numeric_limits<double>::infinity());
        for (int i = 0; i < num_bodies; ++i) {
            Eigen::MatrixXd V = bodies.body_rest_positions(i)
                * bodies[i].principal_rotation().transpose();
            for (int r = 0; r < V.rows(); ++r) {
                scene_min = scene_min.cwiseMin(V.row(r).transpose());
                scene_max = scene_max.cwiseMax(V.row(r).transpose());
            }
        }
        // Size the ground quad to the scene (≈5× the bounding-box diagonal) so
        // the plane spans the scene without dwarfing small scenes like the
        // bolt. half_size is the half-extent, so the full width is 2·half_size.
        const double diag = (scene_max - scene_min).norm();
        const double half_size = diag > 0.0 ? 2.5 * diag : 2.5;

        for (size_t p = 0; p < num_planes; ++p) {
            const auto& plane = bodies.planes[p];
            Eigen::Vector3d n = plane.normal().normalized();
            Eigen::Vector3d ref = (std::abs(n.x()) < 0.9)
                ? Eigen::Vector3d::UnitX()
                : Eigen::Vector3d::UnitY();
            Eigen::Vector3d u = n.cross(ref).normalized();
            Eigen::Vector3d v = n.cross(u).normalized();

            // vertices relative to plane origin (so node translation places
            // them)
            Eigen::Vector3d origin = -plane.offset() * plane.normal();
            std::array<Eigen::Vector3d, 4> verts { {
                origin + (u * half_size + v * half_size),
                origin + (-u * half_size + v * half_size),
                origin + (-u * half_size + -v * half_size),
                origin + (u * half_size + -v * half_size),
            } };

            // write vertex positions as floats (local coordinates = verts -
            // origin)
            Eigen::Vector3f local_min =
                Eigen::Vector3f::Constant(std::numeric_limits<Float>::max());
            Eigen::Vector3f local_max =
                Eigen::Vector3f::Constant(std::numeric_limits<Float>::lowest());
            for (int vi = 0; vi < 4; ++vi) {
                Eigen::Vector3d local = verts[vi] - origin;
                for (int d = 0; d < 3; ++d) {
                    Float vd = static_cast<Float>(local[d]);
                    local_min[d] = std::min<float>(local_min[d], vd);
                    local_max[d] = std::max<float>(local_max[d], vd);
                    std::memcpy(&byte_data[byte_i], &vd, sizeof(Float));
                    byte_i += sizeof(Float);
                }
            }

            // The glTF 2.0 spec requires min/max on POSITION accessors
            Accessor& vert_accessor =
                model.accessors[4 * num_bodies + 1 + 2 * p];
            for (int d = 0; d < 3; ++d) {
                vert_accessor.minValues.push_back(local_min[d]);
                vert_accessor.maxValues.push_back(local_max[d]);
            }

            unsigned int faces[6] = { 0, 1, 2, 0, 2, 3 };
            for (int fi = 0; fi < 6; ++fi) {
                unsigned int f = faces[fi];
                std::memcpy(&byte_data[byte_i], &f, sizeof(unsigned int));
                byte_i += sizeof(unsigned int);
            }
        }
    }
    assert(byte_i == byte_data.size());

    model.buffers.emplace_back().data = byte_data;
    return TinyGLTF().WriteGltfSceneToFile(
        &model, filename,
        /*embedImages=*/true, embed_buffers, prettyPrint, write_binary);
}

} // namespace ipc::rigid
