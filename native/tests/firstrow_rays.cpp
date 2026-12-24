// 8025 clearance checks: rays rotated from the published X=2.35 mm station.
// All ray intersections are recovered from signed polygon fans, including
// warped faces; sequence must agree with the actual prism connectivity.
#include "fv_stencil.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace meshflow;
void inspect(const char *src, const char *dst, bool assembled) {
  auto m = read_polymesh(src);
  build_cells(m);
  fv::Stencil st(m);
  auto other = [&](int i, int c) {
    auto &f = m.faces[i];
    if (f.owner == c) return f.neighbour;
    if (f.neighbour != c) throw std::runtime_error("not adjacent");
    return f.owner;
  };
  std::vector<int> levels(m.cells.size()), tags(m.faces.size());
  for (auto &p : m.patches) {
    // Distinguish physical patch names from original CAD face IDs. A shroud
    // group may contain several original faces; do not guess a CAD ID.
    if (!assembled && !p.name.starts_with("face_")) throw std::runtime_error("raw CAD tags expected");
    int id = assembled ? -1 : std::stoi(p.name.substr(5));
    if (assembled && p.name == "wall_shroud") id = -2;
    if (assembled && p.name.starts_with("wall_blade_") && p.name.ends_with("_tip")) {
      int blade = std::stoi(p.name.substr(11, 2));
      if (blade >= 1 && blade <= 7) id = -10 - blade;
    }
    for (int i = p.start; i < p.start + p.count; ++i) tags[i] = id;
  }
  for (auto [wall, d] : m.layer_depths) {
    int base = wall, c = m.faces[base].owner;
    for (int k = 1; k <= d; ++k) {
      if (c < 0 || !m.is_layer(c) || levels[c]) throw std::runtime_error("bad column");
      levels[c] = k;
      if (k < d) {
        int j = -1;
        for (int i : m.cell_faces[c])
          if (i != base && m.faces[i].nodes.size() != 4) {
            if (j >= 0) throw std::runtime_error("bad base");
            j = i;
          }
        if (j < 0) throw std::runtime_error("no base");
        base = j;
        c = other(j, c);
      }
    }
  }
  std::ofstream log(std::string(dst) + "-weights.csv");
  log << std::setprecision(14) << "face,owner,neighbour,x_mm,y_mm,z_mm,fvWeight,skew\n";
  std::vector<int> ids;
  for (int i = 0; i < int(m.faces.size()); ++i) {
    auto &f = m.faces[i];
    auto &g = st.faces[i];
    if (f.neighbour >= 0) {
      double a = dot(g.centroid - st.centres[f.owner], g.normal),
             b = dot(st.centres[f.neighbour] - g.centroid, g.normal);
      double w = std::min(a, b) / (a + b);
      if (w < .05) {
        auto p = g.centroid * 1e3;
        log << i << ',' << f.owner << ',' << f.neighbour << ',' << p.x << ',' << p.y << ',' << p.z << ','
            << w << ',' << st.skew(m, i) << '\n';
      }
    }
    double lo = 1, hi = -1, r = 0;
    for (int v : f.nodes) {
      auto p = m.points[v];
      lo = std::min(lo, p.y);
      hi = std::max(hi, p.y);
      r = std::max(r, p.x * p.x + p.z * p.z);
    }
    if (lo <= -.01025 && hi >= -.01075 && r > .034 * .034) ids.push_back(i);
  }
  std::ofstream out(std::string(dst) + "-rays.csv");
  out << std::setprecision(14) << "ray,Y_mm,tip,wall,gap_mm,core_cells,full,levels,cells\n";
  int total = 0;
  for (int n = 0; n < 7; ++n)
    for (double Y : {-10.5, -10.75, -10.25}) {
      double a = 2 * std::numbers::pi * n / 7, cs = std::cos(a), sn = std::sin(a);
      auto local = [&](Vec3 p) {
        return Vec3{cs * p.x - sn * p.z - .00235, p.y - Y * .001, sn * p.x + cs * p.z};
      };
      std::vector<std::pair<double, int>> hits;
      for (int i : ids) {
        auto &loop = m.faces[i].nodes;
        auto o = local(st.faces[i].centroid), x = local(m.points[loop.back()]);
        for (int v : loop) {
          auto y = local(m.points[v]);
          double d = cross(x - o, y - o).z;
          if (std::abs(d) > 1.e-23) {
            double u = cross(y, o).z / d, b = cross(o, x).z / d, c = 1 - u - b;
            if (std::min({u, b, c}) >= -1.e-10) {
              double loc = (x.z * u + y.z * b + o.z * c) * 1000;
              if (loc > 34 && loc < 39.5 &&
                  (hits.empty() || hits.back().second != i || std::abs(loc - hits.back().first) > 1.e-8))
                hits.emplace_back(loc, i);
            }
          }
          x = y;
        }
      }
      std::sort(hits.begin(), hits.end());
      std::vector<int> boundaries;
      for (int i = 0; i < int(hits.size()); ++i)
        if (tags[hits[i].second]) boundaries.push_back(i);
      if (boundaries.size() < 2) throw std::runtime_error("unbounded line");
      int l = boundaries[boundaries.size() - 2], r = boundaries.back();
      int tip = tags[hits[l].second], wall = tags[hits[r].second];
      int c = m.faces[hits[l].second].owner;
      std::set<int> core;
      std::string seq, values, cells;
      for (int j = l + 1; j <= r; ++j) {
        if (c < 0 || hits[j].first <= hits[j - 1].first + 1.e-8) throw std::runtime_error("ray order");
        int k = levels[c];
        if (!k && !m.transition_cells.contains(c)) core.insert(c);
        if (seq.empty() || seq.back() != '0' + k) seq += char('0' + k);
        values += std::to_string(k) + "/";
        cells += std::to_string(c) + "/";
        c = other(hits[j].second, c);
      }
      bool ends = assembled ? (tip <= -11 && tip >= -17 && wall == -2)
                            : (tip >= 33 && (tip - 33) % 10 == 0 && wall == 2);
      bool ok = c == -1 && ends && seq == "123404321";
      total += ok;
      out << n << ',' << Y << ',';
      if (assembled)
        out << (tip <= -11 ? "wall_blade_0" + std::to_string(-tip - 10) + "_tip," : "other,") << (wall == -2 ? "wall_shroud" : "other");
      else
        out << tip << ',' << wall;
      out << ',' << hits[r].first - hits[l].first << ','
          << core.size() << ',' << ok << ',' << values << ',' << cells << '\n';
    }
  std::cout << "both walls four levels: " << total << "/21\n";
  if (total != 21) throw std::runtime_error("partial tip coverage");
}
int main(int argc, char **argv) try {
  bool assembled = argc == 4 && std::string(argv[3]) == "--assembled";
  if (argc != 3 && !assembled) return 2;
  inspect(argv[1], argv[2], assembled);
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
