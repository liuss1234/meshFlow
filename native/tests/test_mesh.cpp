#include <cmath>
#include <thread>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "meshflow/mesh.hpp"
#include "meshflow/parallel.hpp"

namespace {

int failures = 0;

void expect(bool condition, const std::string& message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

void expect_close(double actual, double expected, double tolerance, const std::string& message) {
  if (std::abs(actual - expected) > tolerance) {
    std::cerr << "FAIL: " << message << " actual=" << actual << " expected=" << expected << '\n';
    ++failures;
  }
}

std::vector<meshflow::Vec3> unit_cube_points() {
  return {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
          {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
}

std::vector<meshflow::Face> unit_cube_faces() {
  // 外法向绕向：每个面按逆时针，从外部看为正。
  const std::vector<std::vector<int>> nodes = {
      {0, 4, 7, 3},  // x=0
      {1, 2, 6, 5},  // x=1
      {0, 1, 5, 4},  // y=0
      {3, 7, 6, 2},  // y=1
      {0, 3, 2, 1},  // z=0
      {4, 5, 6, 7},  // z=1
  };
  std::vector<meshflow::Face> faces;
  for (const std::vector<int>& face_nodes : nodes) {
    meshflow::Face face;
    face.nodes = face_nodes;
    face.owner = 0;
    faces.push_back(face);
  }
  return faces;
}

void test_unit_cube() {
  const std::vector<meshflow::Vec3> points = unit_cube_points();
  const std::vector<meshflow::Face> faces = unit_cube_faces();
  const std::vector<int> cell_faces = {0, 1, 2, 3, 4, 5};

  for (int index = 0; index < 6; ++index) {
    const meshflow::FaceGeometry geometry = meshflow::face_geometry(points, faces[index].nodes);
    expect_close(geometry.area, 1.0, 1e-12, "unit cube face area");
  }

  const double volume = meshflow::signed_cell_volume(points, faces, cell_faces);
  expect_close(volume, 1.0, 1e-12, "unit cube volume");

  const meshflow::Vec3 centroid = meshflow::cell_centroid(points, faces, cell_faces);
  expect_close(centroid.x, 0.5, 1e-12, "centroid x");
  expect_close(centroid.y, 0.5, 1e-12, "centroid y");
  expect_close(centroid.z, 0.5, 1e-12, "centroid z");

  // 反向绕向必须得到负体积，用于识别朝向错误。
  std::vector<meshflow::Face> inverted = faces;
  for (meshflow::Face& face : inverted) {
    std::vector<int> reversed(face.nodes.rbegin(), face.nodes.rend());
    face.nodes = reversed;
  }
  expect(meshflow::signed_cell_volume(points, inverted, cell_faces) < 0.0,
         "inverted winding yields negative volume");
}

void test_face_normal() {
  const std::vector<meshflow::Vec3> points = unit_cube_points();
  const std::vector<meshflow::Face> faces = unit_cube_faces();
  const meshflow::FaceGeometry geometry = meshflow::face_geometry(points, faces[0].nodes);
  expect_close(geometry.normal.x, -1.0, 1e-12, "x=0 face normal x");
  expect_close(geometry.normal.y, 0.0, 1e-12, "x=0 face normal y");
  expect_close(geometry.normal.z, 0.0, 1e-12, "x=0 face normal z");
}

void test_parallel_threads() {
  // 全局并行核心数：非法值夹取到 [1, 硬件逻辑核心数]。
  const int limit = meshflow::hardware_threads();
  expect(limit >= 1, "hardware_threads at least one");
  const int original = meshflow::parallel_threads();
  meshflow::set_parallel_threads(0);
  expect(meshflow::parallel_threads() == 1, "threads clamp low");
  meshflow::set_parallel_threads(limit + 1024);
  expect(meshflow::parallel_threads() == limit, "threads clamp high");
  meshflow::set_parallel_threads(1);
  const int chosen = meshflow::parallel_threads();
  {
    meshflow::ScopedParallelThreads scope(0);
    expect(meshflow::parallel_threads() == chosen, "recipe inherit keeps global value");
  }
  {
    meshflow::ScopedParallelThreads scope(limit);
    expect(meshflow::parallel_threads() == limit, "scoped override applies");
    int other = 0;
    std::thread worker([&]{ other = meshflow::parallel_threads(); });
    worker.join();
    expect(other == chosen, "a job must not override another thread's default");
  }
  expect(meshflow::parallel_threads() == chosen, "scoped override restores previous");
  meshflow::set_parallel_threads(original);
}

}  // namespace

int main() {
  test_unit_cube();
  test_face_normal();
  test_parallel_threads();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "core mesh checks passed\n";
  return EXIT_SUCCESS;
}
