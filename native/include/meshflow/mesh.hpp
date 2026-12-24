// 核心网格数据结构：与 Python 版 polyMesh 契约保持一致的最小集合。
#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace meshflow {

struct Vec3 {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;

  Vec3 operator+(const Vec3& other) const { return {x + other.x, y + other.y, z + other.z}; }
  Vec3 operator-(const Vec3& other) const { return {x - other.x, y - other.y, z - other.z}; }
  Vec3 operator*(double scale) const { return {x * scale, y * scale, z * scale}; }
  Vec3 operator/(double scale) const { return {x / scale, y / scale, z / scale}; }
  Vec3& operator+=(const Vec3& other) {
    x += other.x;
    y += other.y;
    z += other.z;
    return *this;
  }
};

double dot(const Vec3& a, const Vec3& b);
Vec3 cross(const Vec3& a, const Vec3& b);
double norm(const Vec3& value);

struct Face {
  std::vector<int> nodes;
  int owner = -1;
  int neighbour = -1;
};

struct Patch {
  std::string name;
  std::string type;
  std::string bc;
  int start = 0;
  int count = 0;
};

struct Cell {
  std::string type = "polyhedron";
  std::vector<int> nodes;
  // 仅多面体需要显式面表；其余类型由类型表推导。面内一律是全局节点索引。
  std::vector<std::vector<int>> faces;
};

// 单元的局部面，节点索引已映射为全局点索引。多面体直接返回显式面表。
std::vector<std::vector<int>> cell_local_faces(const Cell& cell);

// Generation only: solve relative face winding on a closed shell, then choose
// the global sign using its volume. Never use this to validate stored winding.
double orient_closed_shell(const std::vector<Vec3>& points, std::vector<std::vector<int>>& loops);
double shell_volume(const std::vector<Vec3>& points, const std::vector<std::vector<int>>& loops,
                    const Vec3& reference);

// 把面绕向调整为“法向背离单元中心”，与 Python 版 orient_face 一致。
std::vector<int> orient_face(const std::vector<Vec3>& points, const std::vector<int>& nodes,
                             const Vec3& cell_center);

// 面几何：Newell 法向（未归一化时长度等于面积的两倍）。
struct FaceGeometry {
  Vec3 centroid;
  Vec3 normal;
  double area = 0.0;
};

FaceGeometry face_geometry(const std::vector<Vec3>& points, const std::vector<int>& nodes);
double signed_cell_volume(const std::vector<Vec3>& points, const std::vector<Face>& faces,
                          const std::vector<int>& cell_faces);
// 按单元局部面（自动外法向）算体积，跨单元共享面不会互相抵消。
double cell_volume(const std::vector<Vec3>& points, const Cell& cell);
// 同一算法，但面来自全局面表（polyMesh 读回时没有单元类型信息）。
double cell_volume(const std::vector<Vec3>& points, const std::vector<Face>& faces,
                   const std::vector<int>& cell_faces);
// 由面节点数推断单元类型（与 Python _infer_cell_type 一致）。
std::string infer_cell_type(const std::vector<int>& face_sizes);
Vec3 cell_centroid(const std::vector<Vec3>& points, const std::vector<Face>& faces,
                   const std::vector<int>& cell_faces);

}  // namespace meshflow
