// Read-only FV check of two re-addressed meshes. Link against meshflow_core.
// Compare skew locations using all vertices of a face, not mesh file IDs.
#include "fv_stencil.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <stdexcept>
using namespace meshflow;
using Key = std::vector<std::array<long long, 3>>;
struct Issue {
  int id;
  double angle, skew;
  Vec3 p;
  int owner, neighbour;
};
using Issues = std::map<Key, Issue>;
Key signature(const PolyMesh &m, const Face &f) {
  Key key;
  for (int v : f.nodes) {
    auto a = m.points[v];
    key.push_back({std::llround(a.x * 1e12), std::llround(a.y * 1e12), std::llround(a.z * 1e12)});
  }
  std::sort(key.begin(), key.end());
  return key;
}
struct Band {
  int count = 0, high = 0, bad = 0, skew = 0, tri = 0, weight = 0, vc = 0;
  double angle = 0, maxskew = 0, hiA = 0, area = 0;
  std::vector<double> tail;
  void record(double a, double s, double A, bool t, double w, double ratio) {
    ++count;
    area += A;
    tri += t;
    high += a > 65;
    bad += a > 80;
    skew += s > 4;
    hiA += a > 65 ? A : 0;
    angle = std::max(angle, a);
    maxskew = std::max(maxskew, s);
    tail.push_back(a);
    weight += w < .05;
    vc += ratio <= .01;
  }
  void write(std::ostream &out) {
    std::sort(tail.begin(), tail.end());
    out << count << ',' << tri << ',' << high << ',' << bad << ',' << skew << ',' << angle << ',' << maxskew
        << ',' << tail[std::min(size_t(count - 1), size_t(count * .99))] << ',' << 100 * hiA / area << ','
        << weight << ',' << vc << '\n';
  }
};
void analyze(const char *path, const std::string &name, Issues &known, std::ostream &rows,
             std::ostream &matches, std::ostream &hot) {
  PolyMesh m = read_polymesh(path);
  build_cells(m);
  fv::Stencil stencil(m);
  bool before = name == "before";
  std::map<std::string, Band> bands;
  const int ni = m.patches.front().start;
  std::vector<int> kind(ni), ring(m.cells.size(), 3);
  for (auto &[_, s] : m.polygon_stacks)
    for (int i : s.caps) {
      kind[i] = s.caps.size() == 1 ? 1 : 2;
      auto &f = m.faces[i];
      ring[f.owner == s.cells.back() ? f.neighbour : f.owner] = 1;
    }
  for (int i = 0; i < ni; ++i) {
    auto &f = m.faces[i];
    for (auto [c, d] : {std::pair{f.owner, f.neighbour}, std::pair{f.neighbour, f.owner}})
      if (ring[c] == 1 && ring[d] == 3) ring[d] = 2;
  }
  for (int i = 0; i < int(m.faces.size()); ++i) {
    auto &f = m.faces[i];
    auto &g = stencil.faces[i];
    int c = f.owner, d = f.neighbour;
    double s = stencil.skew(m, i), a = 0, w = .5, ratio = 1;
    Vec3 p = g.centroid * 1000.;
    std::string zone = "boundary";
    if (i < ni) {
      auto x = stencil.centres[d] - stencil.centres[c];
      double z = dot(x, g.normal), b = dot(g.centroid - stencil.centres[c], g.normal);
      if (!(b > 0 && b < z)) throw std::runtime_error("negative face pyramid");
      a = std::acos(std::clamp(z / norm(x), -1., 1.)) * 180 / std::numbers::pi;
      w = std::min(b, z - b) / z;
      ratio = std::min(stencil.volumes[c], stencil.volumes[d]) /
              std::max(stencil.volumes[c], stencil.volumes[d]);
      zone = kind[i] == 1                                                       ? "full_cap"
             : kind[i] == 2                                                     ? "split_cap"
             : m.transition_cells.contains(c) || m.transition_cells.contains(d) ? "rim"
             : m.is_layer(c) && m.is_layer(d)                                   ? "layer_pair"
             : m.is_layer(c) || m.is_layer(d)                                   ? "other_cap"
             : std::min(ring[c], ring[d]) == 1                                  ? "back_one"
             : std::min(ring[c], ring[d]) == 2                                  ? "back_two"
                                                                                : "core";
      bands["internal"].record(a, s, g.area, f.nodes.size() == 3, w, ratio);
    }
    bands[zone].record(a, s, g.area, f.nodes.size() == 3, w, ratio);
    if (a > 80 || s > 4)
      hot << name << ',' << zone << ',' << i << ',' << c << ',' << d << ',' << p.x << ',' << p.y << ','
          << p.z << ',' << a << ',' << s << '\n';
    if (before && s > 4) known[signature(m, f)] = {i, a, s, p, c, d};
    if (!before && f.nodes.size() == 4 && zone == "layer_pair" && !known.empty()) {
      auto j = known.find(signature(m, f));
      if (j != known.end()) {
        auto q = j->second;
        matches << q.id << ',' << i << ',' << q.owner << ',' << q.neighbour << ',' << c << ',' << d << ','
                << p.x << ',' << p.y << ',' << p.z << ',' << q.angle << ',' << a << ',' << q.skew << ','
                << s << ',' << norm(p - q.p) << '\n';
        known.erase(j);
      }
    }
  }
  for (auto &[k, b] : bands) {
    rows << name << ',' << k << ',';
    b.write(rows);
  }
  rows.flush();
}
int main(int argc, char **argv) try {
  if (argc != 4) return 2;
  std::string root = argv[3];
  std::ofstream rows(root + "-zones.csv"), matches(root + "-tracked.csv"), hot(root + "-hot.csv");
  if (!rows || !matches || !hot) throw std::runtime_error("output");
  rows << std::setprecision(13)
       << "run,zone,faces,tri,over65,over80,skew4,maxAngle,maxSkew,p99,areaHighPct,fvLowWeight,fvLowVC\n";
  hot << std::setprecision(13) << "run,zone,id,owner,neighbour,x_mm,y_mm,z_mm,deg,skew\n";
  matches << std::setprecision(13)
          << "old_id,new_id,old_owner,old_neighbour,new_owner,new_neighbour,x_mm,y_mm,z_mm,old_deg,new_deg,"
             "old_skew,new_skew,drift_mm\n";
  Issues known;
  analyze(argv[1], "before", known, rows, matches, hot);
  std::cout << "baseline high skew " << known.size() << std::endl;
  analyze(argv[2], "after", known, rows, matches, hot);
  std::cout << "unmatched " << known.size() << std::endl;
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << std::endl;
  return 1;
}
