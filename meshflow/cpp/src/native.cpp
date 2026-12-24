#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace py = pybind11;

using Vec3 = std::array<double, 3>;

namespace {

Vec3 cross(const Vec3& a, const Vec3& b) {
    return {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    };
}

std::tuple<Vec3, Vec3, double> face_geometry(
    const py::array_t<double, py::array::c_style | py::array::forcecast>& points,
    const std::vector<int>& face) {
    if (points.ndim() != 2 || points.shape(1) != 3) {
        throw std::invalid_argument("points must have shape (n, 3)");
    }
    if (face.size() < 3) {
        throw std::invalid_argument("face must contain at least three node indices");
    }

    const auto p = points.unchecked<2>();
    const auto n = static_cast<py::ssize_t>(points.shape(0));

    Vec3 centroid{0.0, 0.0, 0.0};
    Vec3 normal{0.0, 0.0, 0.0};
    for (int index : face) {
        if (index < 0 || index >= n) {
            throw std::out_of_range("face node index out of range");
        }
    }
    for (std::size_t i = 0; i < face.size(); ++i) {
        const int a = face[i];
        const int b = face[(i + 1) % face.size()];
        const Vec3 pa{p(a, 0), p(a, 1), p(a, 2)};
        const Vec3 pb{p(b, 0), p(b, 1), p(b, 2)};
        const Vec3 c = cross(pa, pb);
        normal[0] += c[0];
        normal[1] += c[1];
        normal[2] += c[2];
        centroid[0] += pa[0];
        centroid[1] += pa[1];
        centroid[2] += pa[2];
    }

    const double count = static_cast<double>(face.size());
    centroid[0] /= count;
    centroid[1] /= count;
    centroid[2] /= count;

    const double norm = std::sqrt(
        normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
    const double area = 0.5 * norm;
    if (norm > 0.0) {
        normal[0] /= norm;
        normal[1] /= norm;
        normal[2] /= norm;
    }
    return {centroid, normal, area};
}

}  // namespace

PYBIND11_MODULE(_meshflow_native, m) {
    m.doc() = "Native kernels for meshflow";
    m.def("version", []() { return std::string("0.1.0"); });
    m.def(
        "face_geometry",
        &face_geometry,
        py::arg("points"),
        py::arg("face"),
        "Return (centroid, unit normal, area) for a polygon.");
}
