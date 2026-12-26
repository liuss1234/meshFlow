#include "meshflow/polyhedral.hpp"
#include "meshflow/checks.hpp"
#include "fv_stencil.hpp"
#include <optional>
#include "layer_dual.hpp"
#include "ordered_nodes.hpp"
#include "volume_moments.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

namespace meshflow {
namespace {
// Dimensionless penalties for the *same* internal-face tests as check_mesh.
// Leave a small buffer inside each limit. Invalid geometry is never rewarded.
struct Quality {
  Criteria limits;
  const double cutoff=std::cos(kGenerationAngleTarget*std::numbers::pi/180.);
  double operator()(const FaceGeometry& g,Vec3 a,Vec3 b,bool buffer=true) const {
    const Vec3 d=b-a;
    const double L=norm(d), h=dot(g.normal,d);
    if (!(L>0 && h>0 && g.area>0)) return 1e8;
    const double alpha=dot(g.normal,g.centroid-a)/h;
    const double weight=std::min(alpha,1.-alpha);
    const double skew=norm(g.centroid-a-d*alpha)/L;
    const auto penalty=[](double x){return x>0 ? x*x : 0.;};
    if (!buffer) return penalty(cutoff-h/L)+penalty(3*(limits.min_face_weight-weight))+
                         penalty(skew/limits.skewness_fail-1);
    return penalty(cutoff+.018-h/L)+penalty(3*(limits.min_face_weight+.003-weight))+
           penalty(skew/limits.skewness_fail-.98);
  }
};

template<class T> void unique_ids(std::vector<T>& ids) {
  std::sort(ids.begin(),ids.end());
  ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
}

// Preserve the sign of every previously positive subtriangle in the
// centroid fan. Some legacy dual polygons are already warped; do not create
// any new folds when correcting a neighbouring non-orthogonal face.
std::vector<double> fan(const PolyMesh& m,int id,const FaceGeometry& g) {
  const auto& loop=m.faces[id].nodes;
  std::vector<double> result;
  for (std::size_t j=0;j<loop.size();++j) {
    const auto a=m.points[loop[j]]-g.centroid,b=m.points[loop[(j+1)%loop.size()]]-g.centroid;
    result.push_back(dot(cross(a,b),g.normal));
  }
  return result;
}
} // namespace

// Local, quality-driven pattern search. No boundary or layer vertex moves;
// only the one-ring of a failing internal face is eligible. Each trial is
// scored over ALL affected faces, including those whose cell centre alone
// moves. No coordinate change is made when the original mesh passes.
std::size_t improve_interior(PolyMesh& m,bool protect_corners) {
  const Quality loss{Criteria{},std::cos((protect_corners?63.:kGenerationAngleTarget)*std::numbers::pi/180.)};
  const std::size_t np=m.points.size(),nc=m.cells.size(),nf=m.faces.size();
  std::vector<Vec3> center(nc);
  std::vector<FaceGeometry> geom(nf);
  std::vector<bool> locked(np),moved(np);
  for (std::size_t c=0;c<nc;++c) {
    const auto& cell=m.cells[c];
    const bool freeze=(cell.type!="polyhedron" && cell.type!="tet") || m.transition_cells.contains(c);
    for (int v:cell.nodes) {center[c]+=m.points[v]; if (freeze) locked[v]=true;}
    center[c]=center[c]/static_cast<double>(cell.nodes.size());
  }
  auto score=[&](int i) {
    const auto& f=m.faces[i];
    if (f.neighbour<0) return 0.;
    double value=loss(geom[i],center[f.owner],center[f.neighbour]);
    if (protect_corners) {
      const auto& g=geom[i];
      const double h=dot(g.normal,center[f.neighbour]-center[f.owner]);
      if (!(h>0)) return 1e8;
      const double r=dot(g.normal,g.centroid-center[f.owner])/h;
      // At a clipped corner, prioritise a usable interpolation weight
      // over reducing several moderate non-orthogonality warnings.
      const double deficit=std::max(loss.limits.min_face_weight+.002-std::min(r,1-r),0.);
      value+=1e5*deficit*deficit;
    }
    return value;
  };
  std::vector<int> hot;
  for (std::size_t i=0;i<nf;++i) {
    const auto& f=m.faces[i];
    geom[i]=face_geometry(m.points,f.nodes);
    if (f.neighbour<0) for (int v:f.nodes) locked[v]=true;
    if (f.neighbour>=0 && loss(geom[i],center[f.owner],center[f.neighbour],false)>0)
      hot.push_back(static_cast<int>(i));
  }
  if (hot.empty()) return 0;
  std::optional<fv::Stencil> stencil;
  if (protect_corners) stencil.emplace(m);
  const auto origin=m.points;
  std::vector<std::vector<int>> cells(np),faces(np);
  std::vector<double> size(np,1e100);
  for (std::size_t i=0;i<nf;++i) {
    const auto& f=m.faces[i];
    for (std::size_t j=0;j<f.nodes.size();++j) {
      const int v=f.nodes[j]; if (locked[v]) continue;
      const int w=f.nodes[(j+1)%f.nodes.size()];
      size[v]=std::min(size[v],norm(origin[v]-origin[w]));
      faces[v].push_back(i);cells[v].push_back(f.owner);cells[v].push_back(f.neighbour);
    }
  }
  auto volume=[&](int c) {
    double sum=0;
    for (int i:m.cell_faces[c]) {
      const auto& g=geom[i];
      sum+=(m.faces[i].owner==c?1:-1)*dot(g.normal,g.centroid-center[c])*g.area;
    }
    return sum/3;
  };
  std::vector<double> min_volume(nc);
  for (std::size_t i=0;i<nc;++i) min_volume[i]=.5*volume(i);
  constexpr std::array<Vec3,6> directions{{{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}}};
  for (int iter=0;iter<24 && !hot.empty();++iter) {
    std::vector<int> candidates, next;
    for (int i:hot) {
      const auto& f=m.faces[i];
      for (int v:f.nodes) if (!locked[v]) candidates.push_back(v);
      if (iter>=2) for (int c:{f.owner,f.neighbour})
        for (int v:m.cells[c].nodes) if (!locked[v]) candidates.push_back(v);
    }
    unique_ids(candidates);
    if (candidates.empty() || candidates.size()>30000) break;
    for (int v:candidates) {
      unique_ids(cells[v]);
      std::vector<int> star;
      std::vector<Vec3> centers;
      for (int c:cells[v]) {
        centers.push_back(center[c]);
        star.insert(star.end(),m.cell_faces[c].begin(),m.cell_faces[c].end());
      }
      unique_ids(star);
      auto value=[&](){double total=0; for (int i:star) total+=score(i); return total;};
      const double previous=value(); if (previous<1e-15) continue;
      const Vec3 start=m.points[v];
      Vec3 best=start; double best_value=previous;
      std::vector<FaceGeometry> old;
      std::vector<std::vector<double>> signs;
      for (int i:faces[v]) {old.push_back(geom[i]);signs.push_back(fan(m,i,geom[i]));}
      auto set=[&](Vec3 p) {
        m.points[v]=p;
        for (std::size_t k=0;k<cells[v].size();++k) {
          int c=cells[v][k];
          center[c]=centers[k]+(p-start)/static_cast<double>(m.cells[c].nodes.size());
        }
        for (int i:faces[v]) geom[i]=face_geometry(m.points,m.faces[i].nodes);
      };
      auto valid=[&](){
        if (stencil) {
          for (int i:faces[v]) stencil->update_face(m,i);
          for (int c:cells[v]) stencil->update_cell(m,c);
          for (int i:star) {
            const auto contact=stencil->contact(m,i);
            if (!contact.valid() || contact.skew>loss.limits.skewness_fail-.02 ||
                contact.weight<loss.limits.min_face_weight) return false;
            auto& f=m.faces[i];
            if (f.neighbour<0) continue;
            const auto& g=geom[i];
            const double h=dot(g.normal,center[f.neighbour]-center[f.owner]);
            const double r=dot(g.normal,g.centroid-center[f.owner]);
            if (!(h>0 && std::min(r,h-r)>0)) return false;
            if (!(stencil->volumes[f.owner]>0 && stencil->volumes[f.neighbour]>0)) return false;
          }
        }
        for (int c:cells[v]) if (!(volume(c)>std::max(0.,min_volume[c]))) return false;
        for (std::size_t k=0;k<faces[v].size();++k) {
          const int i=faces[v][k]; const auto& g=geom[i];
          if (!(g.area>.5*old[k].area && dot(g.normal,old[k].normal)>.75)) return false;
          for (int w:m.faces[i].nodes) if (w!=v && norm(m.points[v]-m.points[w])<.12*norm(origin[v]-origin[w]))
            return false;
          if (m.faces[i].nodes.size()==3) continue;
          const auto now=fan(m,i,g);
          for (std::size_t j=0;j<now.size();++j)
            if (signs[k][j]>0 && now[j]<=0) return false;
        }
        return true;
      };
      const double step=size[v]*std::ldexp(.12,-(iter/4));
      for (const auto& d:directions) {
        const auto p=start+d*step;
        if (norm(p-origin[v])>.52*size[v]) continue;
        set(p);const double loss_here=value();
        if (loss_here+1e-16<best_value && valid()) {best_value=loss_here;best=p;}
      }
      set(best);
      if (stencil) {
        for (int i:faces[v]) stencil->update_face(m,i);
        for (int c:cells[v]) stencil->update_cell(m,c);
      }
      if (best_value<previous) moved[v]=true;
      for (int i:star) if (score(i)>1e-15) next.push_back(i);
    }
    unique_ids(next);hot=std::move(next);
  }
  return std::count(moved.begin(),moved.end(),true);
}
// 平面度与非正交联合优化：只移动可动的内部对偶点（不触碰边界点以及
// hex/prism 等层单元顶点）。1) 对相邻多边形面做去掉该点后的平面最小二乘
// 投影，降低 STAR-CCM+ 面翘曲角并修复负扭转；2) 对高非正交面，通过平移
// 单元独占顶点或转动共享面法向，使两单元中心连线靠近面法向。全程用与质量
// 检查一致的约束保护非正交/偏斜/权重/体积/长宽比/凹度等指标。
std::size_t improve_planarity(PolyMesh& m) {
  constexpr double kPi = std::numbers::pi;
  constexpr double kWarpTrigger = 8.0;  // 仅处理翘曲超过该角度的面
  const Criteria q;
  const double kNoTarget = q.non_orthogonal_warn - 2.0;   // 非正交收敛目标角
  const double kNoTrigger = q.non_orthogonal_warn - 0.5;  // 触发修复的非正交角
  constexpr double kNoWeight = 25.0;
  const double kWeightTarget = std::min(0.12, q.min_face_weight + 0.035);
  constexpr double kWeightPenalty = 200000.0;
  const std::size_t np = m.points.size(), nf = m.faces.size(), nc = m.cells.size();
  if (np == 0 || nf == 0 || nc == 0) return 0;

  // 固定不可移动点：边界点、非多面体单元（tet/hex/prism 等）的顶点。
  std::vector<bool> locked(np, false);
  for (const auto& f : m.faces) {
    if (f.neighbour < 0) for (int v : f.nodes) locked[v] = true;
  }
  for (std::size_t c = 0; c < nc; ++c) {
    // tet 的顶点只受体积/凹度保护即可（正体积保证 scaled Jacobian 不翻转）；
    // hex/prism 保留缩放雅可比口径，继续锁定顶点。
    if (m.cells[c].type == "polyhedron" || m.cells[c].type == "tet") continue;
    for (int v : m.cells[c].nodes) locked[v] = true;
  }

  // 点->面/单元邻接。
  std::vector<std::vector<int>> point_faces(np), point_cells(np);
  for (std::size_t i = 0; i < nf; ++i) {
    for (int v : m.faces[i].nodes) point_faces[v].push_back(static_cast<int>(i));
  }
  for (std::size_t c = 0; c < nc; ++c) {
    for (int v : m.cells[c].nodes) point_cells[v].push_back(static_cast<int>(c));
  }

  // 全局几何缓存（每移动一个点后更新其邻接面与相关单元即可）。
  std::vector<FaceGeometry> geom(nf);
  for (std::size_t i = 0; i < nf; ++i)
    geom[i] = face_geometry(m.points, m.faces[i].nodes);

  auto face_warp = [&](int fi) {
    const auto& f = m.faces[fi];
    if (f.nodes.size() < 4) return 0.0;
    const auto& g = geom[fi];
    if (!(g.area > 0.0) || !(norm(g.normal) > 0.0)) return 0.0;
    double d = 0.0;
    for (std::size_t j = 0; j < f.nodes.size(); ++j) {
      const Vec3& a = m.points[static_cast<std::size_t>(f.nodes[j])];
      const Vec3& b = m.points[static_cast<std::size_t>(f.nodes[(j + 1) % f.nodes.size()])];
      d = std::max(d, std::abs(dot(a - b, g.normal)));
    }
    return 2.0 * std::atan(d / std::sqrt(g.area)) * 180.0 / kPi;
  };
  auto face_twist = [&](int fi) {
    const auto& f = m.faces[fi];
    const auto& g = geom[fi];
    double worst = 1.0;
    const std::size_t count = f.nodes.size();
    for (std::size_t j = 0; j < count; ++j) {
      const Vec3& p = m.points[static_cast<std::size_t>(f.nodes[j])];
      const Vec3& q = m.points[static_cast<std::size_t>(f.nodes[(j + 1) % count])];
      const Vec3 cv = cross(p - g.centroid, q - g.centroid);
      const double ar = 0.5 * norm(cv);
      if (ar > 0.0) worst = std::min(worst, dot(cv / (2.0 * ar), g.normal));
    }
    return worst;
  };
  // 只有邻接热面（翘曲>阈值或扭转<0.05）的可动点才参与搜索。
  std::vector<bool> hot(np, false), no_hot(np, false);
  std::vector<double> severity(np, 0.0);
  for (std::size_t i = 0; i < nf; ++i) {
    const auto& f = m.faces[i];
    if (f.neighbour < 0 || f.nodes.size() < 4) continue;
    const double w = face_warp(static_cast<int>(i));
    const double t = face_twist(static_cast<int>(i));
    if (w <= kWarpTrigger && t >= 0.05) continue;
    for (int v : f.nodes) {
      if (locked[v]) continue;
      hot[v] = true;
      severity[v] = std::max(severity[v], std::max(w, (0.05 - t) * 100.0));
    }
  }

  struct FaceBase {
    int id;
    FaceGeometry g;
    double warp, twist, area;
    double angle = 0.0, skew = 0.0, weight = 1.0, ratio = 1.0;
    bool internal = false;
  };
  struct CellBase {
    int id;
    Vec3 center;
    double volume = 0.0, aspect = 1.0, concavity = 0.0;
    double fixed_min = std::numeric_limits<double>::infinity();
    double fixed_max = 0.0;
    double allow_aspect = 150.0;
    std::vector<int> near;
  };
  auto cell_center = [&](int c) {
    Vec3 sum;
    for (int v : m.cells[static_cast<std::size_t>(c)].nodes) sum += m.points[static_cast<std::size_t>(v)];
    const double n = static_cast<double>(m.cells[static_cast<std::size_t>(c)].nodes.size());
    return n > 0.0 ? sum / n : sum;
  };
  auto cell_volume = [&](int c, const Vec3& center) {
    double v = 0.0;
    for (int fi : m.cell_faces[static_cast<std::size_t>(c)]) {
      const auto& f = m.faces[static_cast<std::size_t>(fi)];
      const auto& g = geom[static_cast<std::size_t>(fi)];
      const double sign = f.owner == c ? 1.0 : -1.0;
      v += sign * dot(g.centroid - center, g.normal) * g.area / 3.0;
    }
    return v;
  };
  // 全局单元中心/体积缓存：移动一个点会改变所属单元的中心与体积，进而
  // 影响这些单元所有面（含不包含该顶点的面）的非正交/偏斜/权重/体积比。
  std::vector<Vec3> cell_center_cache(nc);
  std::vector<double> cell_volume_cache(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    cell_center_cache[c] = cell_center(static_cast<int>(c));
    cell_volume_cache[c] = cell_volume(static_cast<int>(c), cell_center_cache[c]);
  }
  // 额外标记高非正交面所在单元的顶点：移动单元的独占顶点可以平移单元中心，
  // 从而拉近单元连线方向与面法向的夹角。
  for (std::size_t i = 0; i < nf; ++i) {
    const auto& f = m.faces[i];
    if (f.neighbour < 0 || f.nodes.size() < 3) continue;
    const auto& g = geom[i];
    if (!(g.area > 0.0)) continue;
    const Vec3 dir = cell_center_cache[static_cast<std::size_t>(f.neighbour)] -
                     cell_center_cache[static_cast<std::size_t>(f.owner)];
    const double dist = norm(dir);
    if (!(dist > 0.0)) continue;
    const double cosine = std::clamp(dot(g.normal, dir) / dist, -1.0, 1.0);
    const double angle = std::acos(cosine) * 180.0 / kPi;
    if (angle <= kNoTrigger) continue;
    for (int c : {f.owner, f.neighbour}) {
      for (int v : m.cells[static_cast<std::size_t>(c)].nodes) {
        if (locked[v]) continue;
        no_hot[v] = true;
        hot[v] = true;
        severity[v] = std::max(severity[v], angle);
      }
    }
  }
  // 低面权重同样影响有限体积插值有界性：把相关单元的顶点加入热集。
  for (std::size_t i = 0; i < nf; ++i) {
    const auto& f = m.faces[i];
    if (f.neighbour < 0 || f.nodes.size() < 3) continue;
    const auto& g = geom[i];
    if (!(g.area > 0.0)) continue;
    const Vec3 co = cell_center_cache[static_cast<std::size_t>(f.owner)];
    const Vec3 dir = cell_center_cache[static_cast<std::size_t>(f.neighbour)] - co;
    const double pc = dot(g.normal, dir);
    if (!(pc > 0.0)) continue;
    const double alpha = std::clamp(dot(g.normal, g.centroid - co) / pc, 0.0, 1.0);
    const double wt = std::min(alpha, 1.0 - alpha);
    if (wt >= kWeightTarget) continue;
    for (int c : {f.owner, f.neighbour}) {
      for (int v : m.cells[static_cast<std::size_t>(c)].nodes) {
        if (locked[v]) continue;
        no_hot[v] = true;
        hot[v] = true;
        severity[v] = std::max(severity[v], (kWeightTarget - wt) * 1000.0);
      }
    }
  }
  std::vector<int> order;
  for (std::size_t v = 0; v < np; ++v) if (hot[v]) order.push_back(static_cast<int>(v));
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    if (severity[a] != severity[b]) return severity[a] > severity[b];
    return a < b;
  });

  fv::Stencil support(m);
  std::size_t moved_points = 0;
  for (int sweep = 0; sweep < 2; ++sweep) {
  for (int v : order) {
    if (!hot[v]) continue;
    const auto& flist = point_faces[static_cast<std::size_t>(v)];
    if (flist.empty()) continue;
    const auto& clist = point_cells[static_cast<std::size_t>(v)];
    if (clist.empty()) continue;

    // 当前点的局部基线。
    std::vector<FaceBase> fb;
    fb.reserve(flist.size());
    bool has_internal = false;
    double max_warp = 0.0, min_twist = 1.0;
    for (int fi : flist) {
      const auto& f = m.faces[static_cast<std::size_t>(fi)];
      FaceBase b;
      b.id = fi;
      b.g = geom[static_cast<std::size_t>(fi)];
      b.area = b.g.area;
      b.warp = face_warp(fi);
      b.twist = f.nodes.size() >= 4 ? face_twist(fi) : 1.0;
      b.internal = f.neighbour >= 0;
      has_internal |= b.internal;
      if (f.nodes.size() >= 4) {
        max_warp = std::max(max_warp, b.warp);
        min_twist = std::min(min_twist, b.twist);
      }
      fb.push_back(b);
    }
    if (!has_internal) continue;
    // 前面的相邻点移动后，该点邻接面可能已经全部达标，直接跳过。
    if (!no_hot[v] && max_warp <= kWarpTrigger && min_twist >= 0.05) continue;
    std::vector<CellBase> cb;
    cb.reserve(clist.size());
    for (int c : clist) {
      CellBase b;
      b.id = c;
      b.center = cell_center_cache[static_cast<std::size_t>(c)];
      b.volume = cell_volume_cache[static_cast<std::size_t>(c)];
      for (int fi : m.cell_faces[static_cast<std::size_t>(c)]) {
        const auto& loop = m.faces[static_cast<std::size_t>(fi)].nodes;
        for (std::size_t j = 0; j < loop.size(); ++j) {
          const int a = loop[j], d = loop[(j + 1) % loop.size()];
          if (a == v || d == v) {
            const int w = a == v ? d : a;
            if (w != v) b.near.push_back(w);
          } else {
            const double L = norm(m.points[static_cast<std::size_t>(a)] -
                                  m.points[static_cast<std::size_t>(d)]);
            b.fixed_min = std::min(b.fixed_min, L);
            b.fixed_max = std::max(b.fixed_max, L);
          }
        }
      }
      std::sort(b.near.begin(), b.near.end());
      b.near.erase(std::unique(b.near.begin(), b.near.end()), b.near.end());
      double mn = b.fixed_min, mx = b.fixed_max;
      for (int w : b.near) {
        const double L = norm(m.points[static_cast<std::size_t>(v)] -
                              m.points[static_cast<std::size_t>(w)]);
        mn = std::min(mn, L);
        mx = std::max(mx, L);
      }
      b.aspect = (mn > 0.0 && mx > 0.0) ? mx / mn : 1.0;
      b.allow_aspect = b.aspect >= 150.0 ? b.aspect : 150.0;
      for (int fi : m.cell_faces[static_cast<std::size_t>(c)]) {
        const auto& f = m.faces[static_cast<std::size_t>(fi)];
        const auto& g = geom[static_cast<std::size_t>(fi)];
        const Vec3 dir = g.centroid - b.center;
        const double L = norm(dir);
        if (!(L > 0.0) || !(g.area > 0.0)) continue;
        const Vec3 n = g.normal * (f.owner == c ? 1.0 : -1.0);
        const double angle = std::acos(std::clamp(dot(n, dir) / L, -1.0, 1.0)) * 180.0 / kPi;
        b.concavity = std::max(b.concavity, angle - 90.0);
      }
      cb.push_back(std::move(b));
    }
    // 邻居点初始距离（防塌缩约束）。
    std::vector<std::pair<int, double>> near_dist;
    for (const auto& b : fb) {
      for (int w : m.faces[static_cast<std::size_t>(b.id)].nodes) {
        if (w == v) continue;
        const double L = norm(m.points[static_cast<std::size_t>(v)] -
                              m.points[static_cast<std::size_t>(w)]);
        near_dist.emplace_back(w, L);
      }
    }
    std::sort(near_dist.begin(), near_dist.end());
    near_dist.erase(std::unique(near_dist.begin(), near_dist.end(),
                                [](const auto& a, const auto& b) { return a.first == b.first; }),
                    near_dist.end());

    // 所有受单元中心/体积变化影响的面：包含移动点的面 + 受影响单元的全部面。
    std::vector<int> guard_ids;
    guard_ids.reserve(flist.size() + clist.size() * 12);
    for (int fi : flist) guard_ids.push_back(fi);
    for (int c : clist)
      for (int fi : m.cell_faces[static_cast<std::size_t>(c)])
        if (m.faces[static_cast<std::size_t>(fi)].neighbour >= 0) guard_ids.push_back(fi);
    std::sort(guard_ids.begin(), guard_ids.end());
    guard_ids.erase(std::unique(guard_ids.begin(), guard_ids.end()), guard_ids.end());
    std::vector<FaceBase> gb;
    gb.reserve(guard_ids.size());
    for (int fi : guard_ids) {
      const auto& f = m.faces[static_cast<std::size_t>(fi)];
      FaceBase b;
      b.id = fi;
      b.g = geom[static_cast<std::size_t>(fi)];
      b.area = b.g.area;
      b.internal = f.neighbour >= 0;
      if (b.internal && b.area > 0.0) {
        const Vec3& co = cell_center_cache[static_cast<std::size_t>(f.owner)];
        const Vec3& cn = cell_center_cache[static_cast<std::size_t>(f.neighbour)];
        const Vec3 dir = cn - co;
        const double dist = norm(dir);
        if (dist > 0.0) {
          const double cosine = std::clamp(dot(b.g.normal, dir) / dist, -1.0, 1.0);
          b.angle = std::acos(cosine) * 180.0 / kPi;
          const double pc = dot(b.g.normal, dir);
          if (std::abs(pc) > 0.0) {
            const double param = dot(b.g.normal, b.g.centroid - co) / pc;
            const Vec3 x = co + dir * param;
            b.skew = norm(b.g.centroid - x) / dist;
            double w = dot(b.g.normal, b.g.centroid - co) / pc;
            w = std::clamp(w, 0.0, 1.0);
            b.weight = std::min(w, 1.0 - w);
          }
          const double va = std::abs(cell_volume_cache[static_cast<std::size_t>(f.owner)]);
          const double vb = std::abs(cell_volume_cache[static_cast<std::size_t>(f.neighbour)]);
          if (std::max(va, vb) > 0.0) b.ratio = std::min(va, vb) / std::max(va, vb);
        }
      }
      gb.push_back(b);
    }

    double base_no_penalty = 0.0, base_weight_penalty = 0.0;
    for (const auto& b : gb) {
      if (!b.internal) continue;
      if (b.angle > kNoTarget) {
        const double over = b.angle - kNoTarget;
        base_no_penalty += kNoWeight * over * over;
      }
      if (b.weight < kWeightTarget) {
        const double over = kWeightTarget - b.weight;
        base_weight_penalty += kWeightPenalty * over * over;
      }
    }
    // 平面前后的相邻点移动可能已让该点的面全部降温；无热面时直接跳过。
    if (max_warp <= kWarpTrigger && min_twist >= 0.05 &&
        base_no_penalty <= 1e-12 && base_weight_penalty <= 1e-12) continue;
    const double base_energy = [&]() {
      double e = base_no_penalty + base_weight_penalty;
      for (const auto& b : fb) {
        if (m.faces[static_cast<std::size_t>(b.id)].nodes.size() < 4) continue;
        e += b.warp * b.warp;
        const double deficit = std::max(0.0, 0.05 - b.twist);
        e += 2500.0 * deficit * deficit;
      }
      return e;
    }();
    if (!(base_energy > 1e-12)) continue;

    const Vec3 start = m.points[static_cast<std::size_t>(v)];
    double local_edge = std::numeric_limits<double>::infinity();
    for (const auto& kv : near_dist) local_edge = std::min(local_edge, kv.second);
    if (!(local_edge > 0.0) || !std::isfinite(local_edge)) continue;
    const double max_move = 0.35 * local_edge;

    std::vector<int> touched_faces;
    for (int fi : flist) touched_faces.push_back(fi);
    std::sort(touched_faces.begin(), touched_faces.end());
    touched_faces.erase(std::unique(touched_faces.begin(), touched_faces.end()), touched_faces.end());

    auto set_position = [&](const Vec3& p) {
      m.points[static_cast<std::size_t>(v)] = p;
      for (int fi : touched_faces)
        geom[static_cast<std::size_t>(fi)] =
            face_geometry(m.points, m.faces[static_cast<std::size_t>(fi)].nodes);
    };
    auto near_ok = [&](const Vec3& p) {
      for (const auto& kv : near_dist) {
        if (!(norm(p - m.points[static_cast<std::size_t>(kv.first)]) >= 0.20 * kv.second))
          return false;
      }
      return true;
    };
    // 快速能量评估：仅重算包含该点的面，用于筛选候选方向。
    auto local_energy = [&]() {
      double e = 0.0;
      for (const auto& b : fb) {
        const auto& f = m.faces[static_cast<std::size_t>(b.id)];
        if (f.nodes.size() < 4) continue;
        const double w = face_warp(b.id);
        const double t = face_twist(b.id);
        e += w * w;
        const double deficit = std::max(0.0, 0.05 - t);
        e += 2500.0 * deficit * deficit;
      }
      return e;
    };
    // 完整保护检查：仅对能量更优的候选执行，失败时回滚到 start。
    auto guard_ok = [&](const Vec3& p, double& energy_out) {
      set_position(p);
      bool ok = true;
      std::vector<Vec3> centers(cb.size());
      std::vector<double> volumes(cb.size());
      for (std::size_t k = 0; k < cb.size(); ++k) {
        const auto& base = cb[k];
        centers[k] = base.center + (p - start) /
            static_cast<double>(m.cells[static_cast<std::size_t>(base.id)].nodes.size());
        volumes[k] = cell_volume(base.id, centers[k]);
        if (!(volumes[k] > 0.0) || !(volumes[k] > 0.70 * base.volume)) { ok = false; break; }
        if (base.volume >= q.min_volume) {
          if (!(volumes[k] >= q.min_volume)) { ok = false; break; }
        } else if (!(volumes[k] >= 0.95 * base.volume)) { ok = false; break; }
        // 单元长宽比保护（与 dual_grading/dual_joint 一致，避免压出超扁单元）。
        double mn = base.fixed_min, mx = base.fixed_max;
        for (int w : base.near) {
          const double L = norm(p - m.points[static_cast<std::size_t>(w)]);
          mn = std::min(mn, L);
          mx = std::max(mx, L);
        }
        if (mn > 0.0 && mx / mn > base.allow_aspect) { ok = false; break; }
        // 单元凹度保护（质量检查 >80° 判失败）。
        double conc = 0.0;
        for (int fi : m.cell_faces[static_cast<std::size_t>(base.id)]) {
          const auto& ff = m.faces[static_cast<std::size_t>(fi)];
          const auto& gg = geom[static_cast<std::size_t>(fi)];
          const Vec3 dir = gg.centroid - centers[k];
          const double L = norm(dir);
          if (!(L > 0.0) || !(gg.area > 0.0)) continue;
          const Vec3 n = gg.normal * (ff.owner == base.id ? 1.0 : -1.0);
          const double angle = std::acos(std::clamp(dot(n, dir) / L, -1.0, 1.0)) * 180.0 / kPi;
          conc = std::max(conc, angle - 90.0);
        }
        const double allow_conc = base.concavity >= 79.0 ? base.concavity + 0.01 : 79.0;
        if (conc > allow_conc) { ok = false; break; }
      }
      if (!ok) { set_position(start); return false; }

      double energy = 0.0;
      for (const auto& b : fb) {
        const auto& f = m.faces[static_cast<std::size_t>(b.id)];
        const auto& g = geom[static_cast<std::size_t>(b.id)];
        if (b.internal && (!(g.area > 0.5 * b.area) || dot(g.normal, b.g.normal) < 0.92)) {
          ok = false; break;
        }
        if (f.nodes.size() >= 4) {
          const double w = face_warp(b.id);
          const double t = face_twist(b.id);
          if (!(w <= std::max(b.warp, 8.0) + 0.05)) { ok = false; break; }
          const double twist_floor = b.twist >= 0.10 ? 0.08 : b.twist;
          if (t < twist_floor) { ok = false; break; }
          energy += w * w;
          const double deficit = std::max(0.0, 0.05 - t);
          energy += 2500.0 * deficit * deficit;
        }
      }
      if (!ok) { set_position(start); return false; }

      double no_energy = 0.0, weight_energy = 0.0;
      for (const auto& b : gb) {
        if (!b.internal) continue;
        const auto& f = m.faces[static_cast<std::size_t>(b.id)];
        const auto& g = geom[static_cast<std::size_t>(b.id)];
        auto center_of = [&](int c) {
          for (std::size_t k = 0; k < cb.size(); ++k) if (cb[k].id == c) return centers[k];
          return cell_center_cache[static_cast<std::size_t>(c)];
        };
        auto vol_of = [&](int c) {
          for (std::size_t k = 0; k < cb.size(); ++k) if (cb[k].id == c) return volumes[k];
          return cell_volume_cache[static_cast<std::size_t>(c)];
        };
        const Vec3 dir = center_of(f.neighbour) - center_of(f.owner);
        const double dist = norm(dir);
        if (!(dist > 0.0)) { ok = false; break; }
        const double cosine = std::clamp(dot(g.normal, dir) / dist, -1.0, 1.0);
        const double angle = std::acos(cosine) * 180.0 / kPi;
        if (angle > kNoTarget) {
          const double over = angle - kNoTarget;
          no_energy += kNoWeight * over * over;
        }
        const double allow_angle = b.angle <= q.non_orthogonal_warn - 0.01
                                       ? q.non_orthogonal_warn - 0.01
                                       : std::min(b.angle + 1e-9, q.non_orthogonal_fail - 0.5);
        if (angle > allow_angle) { ok = false; break; }
        const double pc = dot(g.normal, dir);
        if (std::abs(pc) > 0.0) {
          const double param = dot(g.normal, g.centroid - center_of(f.owner)) / pc;
          const Vec3 x = center_of(f.owner) + dir * param;
          const double skew = norm(g.centroid - x) / dist;
          const double allow_skew = b.skew <= q.skewness_fail - 0.5
                                        ? q.skewness_fail - 0.5
                                        : std::min(b.skew + 0.01, q.skewness_fail - 0.1);
          if (skew > allow_skew) { ok = false; break; }
          double wt = dot(g.normal, g.centroid - center_of(f.owner)) / pc;
          wt = std::clamp(wt, 0.0, 1.0);
          wt = std::min(wt, 1.0 - wt);
          if (wt < kWeightTarget) {
            const double over = kWeightTarget - wt;
            weight_energy += kWeightPenalty * over * over;
          }
          const double allow_weight = b.weight >= q.min_face_weight
                                          ? q.min_face_weight + 1e-4
                                          : std::max(0.0, b.weight - 1e-6);
          if (wt < allow_weight) { ok = false; break; }
        }
        const double va = std::abs(vol_of(f.owner)), vb = std::abs(vol_of(f.neighbour));
        if (std::max(va, vb) > 0.0) {
          const double ratio = std::min(va, vb) / std::max(va, vb);
          const double allow_ratio = b.ratio > q.min_volume_ratio
                                         ? std::min(b.ratio, q.min_volume_ratio + 0.0005)
                                         : b.ratio;
          if (ratio < allow_ratio) { ok = false; break; }
        }
      }
      if (!ok) { set_position(start); return false; }
      energy_out = energy + no_energy + weight_energy;
      return true;
    };

    // 平面投影：把该点拉向所有相邻多边形面（去掉该点后拟合的平面）的
    // 最小二乘交点。加权残差 Σ w (n·(x-r))^2 的法方程只需求解一次 3x3
    // 线性系统；随后沿该方向按尺度回退并做完整保护检查，比逐坐标搜索快得多。
    double a00 = 0.0, a01 = 0.0, a02 = 0.0, a11 = 0.0, a12 = 0.0, a22 = 0.0;
    Vec3 rhs;
    bool any_plane = false;
    std::vector<int> other;
    for (const auto& b : fb) {
      const auto& f = m.faces[static_cast<std::size_t>(b.id)];
      if (f.nodes.size() < 4) continue;
      other.clear();
      other.reserve(f.nodes.size() - 1);
      for (int u : f.nodes) if (u != v) other.push_back(u);
      if (other.size() < 3) continue;
      const auto g = face_geometry(m.points, other);
      const double nl = norm(g.normal);
      if (!(nl > 0.0) || !(g.area > 0.0)) continue;
      const Vec3 n = g.normal / nl;
      // 权重 1/Area 与 warp 角度^2 的目标量纲一致。
      const double w = 1.0 / std::max(b.area, 1e-30);
      const double r = dot(n, g.centroid - start);
      a00 += w * n.x * n.x; a01 += w * n.x * n.y; a02 += w * n.x * n.z;
      a11 += w * n.y * n.y; a12 += w * n.y * n.z; a22 += w * n.z * n.z;
      rhs.x += w * n.x * r; rhs.y += w * n.y * r; rhs.z += w * n.z * r;
      any_plane = true;
    }
    Vec3 target = start;
    if (any_plane) {
      const double tr = a00 + a11 + a22;
      const double eps = 1e-9 * std::max(tr, 1e-30);
      const double m00 = a00 + eps, m11 = a11 + eps, m22 = a22 + eps;
      const double det = m00 * (m11 * m22 - a12 * a12) -
                         a01 * (a01 * m22 - a12 * a02) +
                         a02 * (a01 * a12 - m11 * a02);
      if (std::abs(det) > 1e-24 * std::max(1.0, tr * tr * tr)) {
        const double i00 = (m11 * m22 - a12 * a12) / det;
        const double i01 = (a02 * a12 - a01 * m22) / det;
        const double i02 = (a01 * a12 - a02 * m11) / det;
        const double i11 = (m00 * m22 - a02 * a02) / det;
        const double i12 = (a01 * a02 - m00 * a12) / det;
        const double i22 = (m00 * m11 - a01 * a01) / det;
        Vec3 x;
        x.x = i00 * rhs.x + i01 * rhs.y + i02 * rhs.z;
        x.y = i01 * rhs.x + i11 * rhs.y + i12 * rhs.z;
        x.z = i02 * rhs.x + i12 * rhs.y + i22 * rhs.z;
        Vec3 cand = start + x;
        const double dist = norm(cand - start);
        if (std::isfinite(dist) && dist > 1e-12) {
          if (dist > max_move) cand = start + (cand - start) * (max_move / dist);
          target = cand;
        }
      }
    }

    // 非正交/低面权重修复方向：对高非正交或低权重的面，估算移动单元
    // 独占顶点所需的位移；与平面投影候选一起按联合能量择优。
    Vec3 no_delta;
    int no_count = 0;
    for (const auto& b : gb) {
      if (!b.internal) continue;
      const bool need_no = b.angle > kNoTrigger;
      const bool need_weight = b.weight < kWeightTarget;
      if (!need_no && !need_weight) continue;
      const auto& f = m.faces[static_cast<std::size_t>(b.id)];
      const Vec3& co = cell_center_cache[static_cast<std::size_t>(f.owner)];
      const Vec3& cn = cell_center_cache[static_cast<std::size_t>(f.neighbour)];
      const Vec3 dir = cn - co;
      const double dist = norm(dir);
      if (!(dist > 0.0)) continue;
      const auto& g = geom[static_cast<std::size_t>(b.id)];
      if (!(g.area > 0.0)) continue;
      const Vec3 n = g.normal;
      auto contains_v = [&](int c) {
        for (int u : m.cells[static_cast<std::size_t>(c)].nodes) if (u == v) return true;
        return false;
      };
      const bool in_owner = contains_v(f.owner);
      const bool in_neighbour = contains_v(f.neighbour);
      const auto it = std::find(f.nodes.begin(), f.nodes.end(), v);
      if (need_no) {
        const double cosine = std::clamp(dot(n, dir) / dist, -1.0, 1.0);
        const double angle = std::acos(cosine) * 180.0 / kPi;
        if (angle > kNoTrigger) {
          const double over = angle - kNoTarget;
          const Vec3 dd = (n * dist - dir) * 0.25;
          // 若 v 位于共享面上，则同时改变两个单元中心；主要通过转动面法向
          // 使其靠近单元连线方向：δn ∝ (b-a)×δ，取 δ ∝ d_perp×(b-a)。
          if (it != f.nodes.end()) {
            const std::size_t cnt = f.nodes.size();
            const std::size_t idx = static_cast<std::size_t>(it - f.nodes.begin());
            const Vec3& prev = m.points[static_cast<std::size_t>(f.nodes[(idx + cnt - 1) % cnt])];
            const Vec3& next = m.points[static_cast<std::size_t>(f.nodes[(idx + 1) % cnt])];
            const Vec3 chord = next - prev;
            const Vec3 d_unit = dir / dist;
            const Vec3 d_perp = d_unit - n * cosine;
            Vec3 rot = cross(d_perp, chord);
            const double rl = norm(rot);
            if (rl > 1e-15) {
              no_delta = no_delta + rot * (0.25 * local_edge / rl * over);
              ++no_count;
            }
          } else if (in_owner && !in_neighbour) {
            no_delta = no_delta - dd * (0.5 * m.cells[static_cast<std::size_t>(f.owner)].nodes.size() * over);
            ++no_count;
          } else if (in_neighbour && !in_owner) {
            no_delta = no_delta + dd * (0.5 * m.cells[static_cast<std::size_t>(f.neighbour)].nodes.size() * over);
            ++no_count;
          }
        }
      }
      if (need_weight && it == f.nodes.end() && in_owner && !in_neighbour) {
        const double pc = dot(n, dir);
        if (pc > 0.0) {
          const double alpha = std::clamp(dot(n, g.centroid - co) / pc, 0.0, 1.0);
          // 把 owner 中心投影参数 alpha 拉向 0.5，从而抬高 min(alpha,1-alpha)。
          const Vec3 shift = n * ((alpha - 0.5) * pc * 0.25);
          no_delta = no_delta +
              shift * static_cast<double>(m.cells[static_cast<std::size_t>(f.owner)].nodes.size());
          ++no_count;
        }
      }
    }
    Vec3 no_target = start;
    if (no_count > 0 && norm(no_delta) > 1e-12) {
      const double dist = norm(no_delta);
      no_target = start + (dist > max_move ? no_delta * (max_move / dist) : no_delta);
    }
    const bool has_no = norm(no_target - start) > 1e-12;

    Vec3 cur = start;
    double cur_energy = base_energy;
    bool any = false;
    std::vector<Vec3> targets;
    if (has_no) targets.push_back(no_target);
    if (norm(target - start) > 1e-12) targets.push_back(target);
    if (has_no && norm(target - start) > 1e-12) {
      Vec3 blend = start + (no_target - start) + (target - start);
      const double dist = norm(blend - start);
      if (dist > max_move) blend = start + (blend - start) * (max_move / dist);
      targets.push_back(blend);
    }
    for (const Vec3& tg : targets) {
      if (norm(tg - start) <= 1e-12) continue;
      bool accepted = false;
      for (double alpha : {1.0, 0.75, 0.5, 0.3, 0.15, 0.07}) {
        const Vec3 cand = start + (tg - start) * alpha;
        if (norm(cand - start) > max_move || !near_ok(cand)) continue;
        if (!has_no) {
          set_position(cand);
          const double e = local_energy();
          if (!(e < cur_energy - 1e-9)) continue;
        }
        double checked = 0.0;
        if (!guard_ok(cand, checked)) continue;
        if (!(checked < cur_energy - 1e-9)) {
          set_position(start);
          continue;
        }
        // Recompute the FV centre for the full cell star. Include boundary
        // faces that did not move, because the owner centre did move.
        auto refresh_support=[&]{
          for (int i:flist) support.update_face(m,i);
          for (int c:clist) support.update_cell(m,c);
        };
        refresh_support();
        bool supported=true;
        for (int c:clist) {
          if (!(support.volumes[c]>0)) supported=false;
          for (int i:m.cell_faces[c])
            if (!(support.skew(m,i)<=q.skewness_fail)) {supported=false;break;}
          if (!supported) break;
        }
        if (!supported) {set_position(start);refresh_support();continue;}
        cur = cand;
        cur_energy = checked;
        any = true;
        accepted = true;
        break;
      }
      if (accepted) break;
    }
    if (any) {
      set_position(cur);
      for (const auto& base : cb) {
        const int c = base.id;
        cell_center_cache[static_cast<std::size_t>(c)] =
            base.center + (cur - start) /
                static_cast<double>(m.cells[static_cast<std::size_t>(c)].nodes.size());
        cell_volume_cache[static_cast<std::size_t>(c)] =
            cell_volume(c, cell_center_cache[static_cast<std::size_t>(c)]);
      }
      ++moved_points;
    } else {
      set_position(start);
    }
  }
  }
  return moved_points;
}

// Quality-based local agglomeration. Keep boundary polygons and every full
// prism intact. A candidate must have one orientable, star-shaped skin and
// strictly fewer failing internal faces without creating a new failure.
enum class RepairKind { angle, rim, volume };
static std::size_t repair(PolyMesh& m,int max_faces,RepairKind kind,
                          std::vector<double> targets={}) {
  const bool clipped=!targets.empty();
  const bool rim_only=kind==RepairKind::rim, jumps=kind==RepairKind::volume;
  const bool both=rim_only || jumps;
  const Quality loss;
  std::vector<Vec3> centers;
  for (const auto& c:m.cells) {
    Vec3 sum; for (int v:c.nodes) sum+=m.points[v];
    centers.push_back(sum/static_cast<double>(c.nodes.size()));
  }
  std::vector<FaceGeometry> g;
  for (const auto& f:m.faces) g.push_back(face_geometry(m.points,f.nodes));
  std::vector<Vec3> centroid;
  std::vector<double> volume;
  if (both) {
    centroid.reserve(m.cells.size());volume.reserve(m.cells.size());
    for (int c=0;c<static_cast<int>(centers.size());++c) {
      double v=0;
      for (int i:m.cell_faces[c]) v+=(m.faces[i].owner==c?1:-1)*g[i].area*dot(g[i].normal,g[i].centroid-centers[c]);
      volume.push_back(v/3.);
    }
    if (jumps && !clipped) {
      bool needed=false;
      for (const auto& f:m.faces) if (f.neighbour>=0) {
        const double a=volume[f.owner],b=volume[f.neighbour];
        if (!(a>0 && b>0)) return 0; // leave invalid shells to the independent checks
        if (std::min(a,b)<=loss.limits.min_volume_ratio*std::max(a,b)) needed=true;
      }
      if (!needed) return 0;
    }
    for (int c=0;c<static_cast<int>(centers.size());++c)
      centroid.push_back(volume_center(m,c,centers[c]));
  }
  std::optional<fv::Stencil> support;
  if(clipped)support.emplace(m);
  auto deficit=[&](int c){
    if(!clipped || !(volume[c]>0 && volume[c]<targets[c]))return 0.;
    return std::log(targets[c]/volume[c])+(volume[c]<loss.limits.min_volume ? 100.:0.);
  };
  // Log volume contrast equals three times the log equivalent-size jump.
  const auto contrast=[&](double a,double b) {
    const double r=std::min(a,b)/std::max(a,b);
    return r<=loss.limits.min_volume_ratio ? 1.+std::log(loss.limits.min_volume_ratio/r) : 0.;
  };
  // Some small termination fans are geometrically valid but have very
  // little volume. Only merge within the rim, never across a full stack.
  auto small=[&](int id){
    return rim_only && m.transition_cells.contains(id) && volume[id]>0 && volume[id]<loss.limits.min_volume;
  };
  auto score=[&](int i){
    const auto& f=m.faces[i];
    if (f.neighbour<0) return 0.;
    if (jumps) return contrast(volume[f.owner],volume[f.neighbour]);
    const auto base=loss(g[i],centers[f.owner],centers[f.neighbour],false);
    return rim_only?base+loss(g[i],centroid[f.owner],centroid[f.neighbour],false):base;
  };
  auto other=[&](int i,int c){const auto& f=m.faces[i];return c==f.owner?f.neighbour:f.owner;};
  struct Pair { int a=-1,b=-1;Vec3 center,centroid,fv_center;double gain=0;std::vector<int> keep,remove; };
  std::vector<bool> deleted(m.faces.size());
  auto consider=[&](int a,int b,Pair& best){
    if (b<0 || m.cells[a].type=="prism" || m.cells[b].type=="prism" ||
        m.transition_cells.contains(a)!=m.transition_cells.contains(b)) return;
    if (rim_only && !m.transition_cells.contains(a)) return;
    if(clipped && !(deficit(a)>0))return;
    if(clipped && volume[a]>=loss.limits.min_volume &&
       (targets[b]<=loss.limits.min_volume || volume[a]+volume[b]>2.5*std::max(targets[a],targets[b])))return;
    Pair trial;trial.a=a;trial.b=b;
    if (both) trial.centroid=(centroid[a]*volume[a]+centroid[b]*volume[b])/(volume[a]+volume[b]);
    std::vector<int> nodes;
    for (int c:{a,b}) for (int i:m.cell_faces[c]) {
      const int j=other(i,c);
      if (j==a || j==b) {
        if (c==a) {trial.remove.push_back(i);trial.gain+=score(i);}
        continue;
      }
      trial.keep.push_back(i);
      const auto& loop=m.faces[i].nodes;
      nodes.insert(nodes.end(),loop.begin(),loop.end());
    }
    if (trial.keep.size()>static_cast<std::size_t>(max_faces)) return;
    if (jumps && ((!clipped && trial.remove.size()!=1) || volume[a]+volume[b]<loss.limits.min_volume)) return;
    if(clipped){
      // A cut tetrahedron often shares TWO facets with the same neighbour.
      // Cancel the entire shared disk, not just the triggering face. Require
      // a compact union and a reduction of the actual volume shortfall.
      const double want=std::max(targets[a],targets[b]), sum=volume[a]+volume[b];
      trial.gain+=deficit(a)+deficit(b)-std::max(0.,std::log(want/sum));
      trial.gain-=.025*std::abs(std::log(sum/want));
    }
    unique_ids(nodes);
    for (int v:nodes) trial.center+=m.points[v];
    trial.center=trial.center/static_cast<double>(nodes.size());
    if(clipped){
      Vec3 moment;
      double weight=0;
      for(int i:trial.keep){
        const auto& f=m.faces[i];const auto& s=support->faces[i];
        const auto delta=s.centroid-trial.center;
        double v=s.area*dot(s.normal,delta)*(f.owner==a || f.owner==b?1.:-1.);
        if(!(v>0))return;
        moment+=delta*v;weight+=v;
      }
      trial.fv_center=trial.center+moment*(.75/weight);
    }
    for (int i:trial.keep) {
      const auto& f=m.faces[i];const bool owner=(f.owner==a || f.owner==b);
      const int far=owner?f.neighbour:f.owner;
      const auto inward=trial.center-g[i].centroid;
      if ((owner?1.:-1.)*dot(inward,g[i].normal)>=-1e-6*norm(inward)) return;
      if (both && (owner?1.:-1.)*dot(trial.centroid-g[i].centroid,g[i].normal)>=0) return;
      if(clipped){
        auto s=support->faces[i];if(!owner)s.normal=s.normal*(-1.);
        auto r=s.centroid-trial.fv_center;
        const double h=dot(r,s.normal);
        if(!(h>0))return;
        Vec3 tangent=r-s.normal*h;double radius=.4*h;
        if(far>=0){
          auto span=support->centres[far]-trial.fv_center;
          double L=norm(span),D=dot(span,s.normal);
          if(!(D>.423*L && std::min(h,D-h)>loss.limits.min_face_weight*D))return;
          tangent=r-span*(h/D);radius=.2*L;
        }
        if(fv::relative_skew(m,i,s,tangent,radius)>loss.limits.skewness_fail-.05)return;
      }
      if (far<0) continue;
      const double was=score(i);
      double now=owner?loss(g[i],trial.center,centers[far],false):loss(g[i],centers[far],trial.center,false);
      if (both) {
        // In particular, a low interpolation weight in one metric cannot
        // be traded for a better angle in the other one.
        if (now>1e-15) return;
        now+=owner?loss(g[i],trial.centroid,centroid[far],false):loss(g[i],centroid[far],trial.centroid,false);
        if (now>1e-15) return;
      }
      if (jumps) {
        // Only eliminate a bad contact; never transfer the jump or introduce
        // a >65 degree face. Check the volume centroid as well as vertex mean.
        const double threshold=std::cos(loss.limits.non_orthogonal_warn*std::numbers::pi/180.);
        for (Vec3 d : {centers[far]-trial.center,centroid[far]-trial.centroid})
          if ((owner?1.:-1.)*dot(g[i].normal,d)<threshold*norm(d)) return;
        now=contrast(volume[a]+volume[b],volume[far]);
      }
      if (now>was+1e-15) return;
      trial.gain+=was-now;
    }
    if (rim_only && (small(a) || small(b))) {
      // Do not move a volume warning from a cell to an adjacent face.
      const double v=volume[a]+volume[b];
      for (int i:trial.keep) {
        const auto& f=m.faces[i];
        int far=f.owner==a || f.owner==b ? f.neighbour : f.owner;
        if (far>=0 && std::min(v,volume[far])<loss.limits.min_volume_ratio*std::max(v,volume[far])) return;
      }
      trial.gain+=std::min(1.,v/loss.limits.min_volume)*.001;
    }
    if (trial.gain<=best.gain+1e-14) return;
    std::vector<std::vector<int>> skin;
    for (int i:trial.keep) skin.push_back(m.faces[i].nodes);
    try { if (!(orient_closed_shell(m.points,skin)>0)) return; }
    catch (const std::invalid_argument&) {return;}
    best=std::move(trial);
  };
  std::size_t count=0;
  for (int pass=0;pass<4;++pass) {
    std::vector<std::pair<double,int>> bad;
    for (int i=0;i<static_cast<int>(m.faces.size());++i) {
      const auto& f=m.faces[i];
      if (deleted[i] || f.neighbour<0) continue;
      if (rim_only && !m.transition_cells.contains(f.owner) && !m.transition_cells.contains(f.neighbour)) continue;
      if(clipped){
        const double priority=std::max(deficit(f.owner),deficit(f.neighbour));
        if(priority>0)bad.emplace_back(priority,i);
      } else if (double value=score(i); value>0) bad.emplace_back(value,i);
      else if (small(f.owner) || small(f.neighbour)) bad.emplace_back(0.,i);
    }
    std::sort(bad.rbegin(),bad.rend());
    const auto before=count;
    for (auto [severity,i]:bad) {
      if (deleted[i] || (!clipped && score(i)<=0 && !small(m.faces[i].owner) && !small(m.faces[i].neighbour))) continue;
      Pair best;
      for (int c:{m.faces[i].owner,m.faces[i].neighbour}) {
        if (clipped ? deficit(c)<=0 : jumps && volume[c]>=volume[other(i,c)]) continue;
        for (int j:m.cell_faces[c]) consider(c,other(j,c),best);
      }
      if (best.a<0) continue;
      const int a=best.a,b=best.b;
      for (int j:best.remove) deleted[j]=true;
      for (int j:best.keep) {
        auto& f=m.faces[j];
        if (f.owner==b) f.owner=a;
        if (f.neighbour==b) f.neighbour=a;
      }
      centers[a]=best.center;
      if(clipped){
        support->centres[a]=best.fv_center;
        targets[a]=std::max(targets[a],targets[b]);
      }
      if (both) {centroid[a]=best.centroid; volume[a]+=volume[b];}
      m.cell_faces[a]=std::move(best.keep);m.cell_faces[b].clear();
      m.cells[a].type="polyhedron";
      ++count;
    }
    if (before==count) break;
  }
  if (count==0) return 0;
  std::vector<int> remap(m.cells.size(),-1);
  std::set<int> transitions;
  int id=0;
  for (std::size_t c=0;c<m.cells.size();++c) if (!m.cell_faces[c].empty()) {
    if (m.transition_cells.contains(c)) transitions.insert(id);
    remap[c]=id++;
  }
  std::map<int,int> plan;
  const int skipped=static_cast<int>(std::count(deleted.begin(),deleted.end(),true));
  for (auto [i,n]:m.layer_depths) plan.emplace(i-skipped,n);
  for (auto& patch:m.patches) patch.start-=skipped;
  int out=0;
  for (int i=0;i<static_cast<int>(m.faces.size());++i) if (!deleted[i]) {
    auto& f=m.faces[i];f.owner=remap.at(f.owner);
    if (f.neighbour>=0) {
      f.neighbour=remap.at(f.neighbour);
      if (f.owner>f.neighbour) {std::swap(f.owner,f.neighbour);std::reverse(f.nodes.begin(),f.nodes.end());}
    }
    if (out!=i) m.faces[out]=std::move(f);
    ++out;
  }
  m.faces.resize(out);
  m.layer_depths=std::move(plan);m.transition_cells=std::move(transitions);
  build_cells(m);
  for (auto& cell:m.cells) if (cell.type!="polyhedron") cell.nodes=ordered_nodes(cell);
  return count;
}

std::size_t repair_pairs(PolyMesh& m,int max_faces) {return repair(m,max_faces,RepairKind::angle);}
std::size_t repair_layer_rim(PolyMesh& m,int max_faces) {return repair(m,max_faces,RepairKind::rim);}
std::size_t repair_volume_jumps(PolyMesh& m,int max_faces) {
  if (!m.layer_depths.empty() || !m.transition_cells.empty()) return 0;
  return repair(m,max_faces,RepairKind::volume);
}

// Absolute minVol and the local patch size are distinct constraints. Only
// user-sized, non-wall CAD patches request an interface buffer. The target
// is a lower bound on equivalent length, not a new quality threshold.
std::vector<double> clipped_targets(const PolyMesh& m,const std::map<std::string,double>& sizes){
  const Criteria limits;
  std::vector<double> goals(m.cells.size(),limits.min_volume);
  for(const auto& p:m.patches){
    auto it=sizes.find(p.name);
    if(p.type!="patch" || it==sizes.end())continue;
    double h=it->second*.55;
    for(int i=p.start;i<p.start+p.count;++i){
      auto& v=goals[m.faces[i].owner];v=std::max(v,h*h*h);
    }
  }
  return goals;
}
std::size_t repair_clipped_dual(PolyMesh& m,int max_faces,const std::map<std::string,double>& sizes){
  if(!m.layer_depths.empty() || !m.transition_cells.empty())return 0;
  auto goals=clipped_targets(m,sizes);
  for(int c=0;c<int(goals.size());++c){
    double v=0;
    auto mean=m.points[m.cells[c].nodes.front()];
    for(int i:m.cell_faces[c]){
      const auto& f=m.faces[i];auto g=face_geometry(m.points,f.nodes);
      v+=g.area*dot(g.normal,g.centroid-mean)*(f.owner==c?1.:-1.);
    }
    if(v>0 && v/3.<goals[c])return repair(m,max_faces,RepairKind::volume,std::move(goals));
  }
  return 0;
}
} // namespace meshflow
