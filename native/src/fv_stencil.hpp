#pragma once
#include "meshflow/polymesh.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace meshflow::fv {
// Rows of a least-squares gradient are neighbour directions, not faces.
// Re-orthogonalize normalized rows (modified Gram-Schmidt, two passes):
// triangulating a contact cannot add a new independent sample.
struct DirectionRank {
  std::array<Vec3,3> q{};
  int rank=0;
  void add(Vec3 v) {
    if (rank==3) return;
    const double length=norm(v);
    if (!(length>0.) || !std::isfinite(length)) return;
    v=v/length;
    for (int pass=0;pass<2;++pass)
      for (int j=0;j<rank;++j) v=v-q[j]*dot(v,q[j]);
    const double residual=norm(v);
    if (residual>1.e-10) q[rank++]=v/residual;
  }
};

// Projected first moment of a polygon, about a local origin. The signed
// projection keeps concave portions subtractive, including on warped faces.
inline Vec3 area_center(const PolyMesh& m, const std::vector<int>& ring, const FaceGeometry& g) {
  if (ring.size()==3 || !(g.area>0)) return g.centroid;
  Vec3 moment;
  auto u=m.points[ring.back()]-g.centroid;
  for (int p:ring) {
    const auto v=m.points[p]-g.centroid;
    moment+=(u+v)*dot(cross(u,v),g.normal);
    u=v;
  }
  return g.centroid+moment/(6*g.area);
}

inline Vec3 area_center(const PolyMesh& m,int i,const FaceGeometry& g){
  return area_center(m,m.faces[i].nodes,g);
}

// Support in the direction of the offset, not just centre-to-centre
// distance. Tiny triangles on a split prism cap need this stricter test.
inline double relative_skew(const PolyMesh& m,const std::vector<int>& loop,const FaceGeometry& g,Vec3 tangent,double radius) {
  const double length=norm(tangent);
  if (length==0) return 0;
  double support=length*radius;
  for (int v:loop) support=std::max(support,std::abs(dot(m.points[v]-g.centroid,tangent)));
  return length*length/support;
}

inline double relative_skew(const PolyMesh& m,int i,const FaceGeometry& g,Vec3 tangent,double radius){
  return relative_skew(m,m.faces[i].nodes,g,tangent,radius);
}

// Independent finite-volume stencil. Keep the native vertex-mean checks too:
// a solver integrating polygon moments may see a different support plane.
struct Stencil {
  std::vector<FaceGeometry> faces;
  std::vector<Vec3> centres;
  std::vector<double> volumes;
  explicit Stencil(const PolyMesh& m): faces(m.faces.size()), centres(m.cells.size()), volumes(m.cells.size()) {
    for (int i=0;i<int(faces.size());++i) update_face(m,i);
    for (int c=0;c<int(centres.size());++c) update_cell(m,c);
  }
  void update_face(const PolyMesh& m,int i) {
    auto& g=faces[i];
    g=face_geometry(m.points,m.faces[i].nodes);
    g.centroid=area_center(m,i,g);
  }
  void update_cell(const PolyMesh& m,int c) {
    const auto& shell=m.cell_faces[c];
    const Vec3 anchor=faces[shell.front()].centroid;
    Vec3 delta;
    for (int i:shell) delta+=faces[i].centroid-anchor;
    const auto ref=anchor+delta/double(shell.size());
    Vec3 moment;
    double weight=0;
    for (int i:shell) {
      const auto& g=faces[i];
      const auto d=g.centroid-ref;
      const double w=dot(d,g.normal)*g.area*(m.faces[i].owner==c?1.:-1.);
      moment+=d*w;
      weight+=w;
    }
    volumes[c]=weight/3;
    centres[c]=weight>0?ref+moment*(.75/weight):ref;
  }
  // Tangential displacement relative to the polygon support radius along
  // that displacement. A projection outside the cell is never admissible.
  double skew(const PolyMesh& m,int i) const {
    const auto& f=m.faces[i];const auto& g=faces[i];
    const auto u=g.centroid-centres[f.owner];
    const double height=dot(u,g.normal);
    if (!(height>0)) return std::numeric_limits<double>::infinity();
    Vec3 tangent=u-g.normal*height;
    double radius=.4*height;
    if (f.neighbour>=0) {
      const auto span=centres[f.neighbour]-centres[f.owner];
      const double separation=dot(span,g.normal);
      if (!(separation>height)) return std::numeric_limits<double>::infinity();
      tangent=u-span*(height/separation);
      radius=.2*norm(span);
    }
    return relative_skew(m,i,g,tangent,radius);
  }
};
}  // namespace meshflow::fv
