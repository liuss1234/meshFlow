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

// Shared by the tentative partition, the final mesh and polyMesh readback.
// A vertex average is not the moment of an asymmetric (or warped) face.
inline FaceGeometry geometry(const PolyMesh& m,const std::vector<int>& loop) {
  auto g=face_geometry(m.points,loop);
  g.centroid=area_center(m,loop,g);
  return g;
}

struct CellMoment { Vec3 centre; double volume=0; };
// get(i) supplies an OUTWARD face. Use the same local reference even when
// an internal contact disappears: summing old moments is inexact on warped skins.
template<class Get> CellMoment moment(std::size_t count, Get get) {
  if (!count) return {};
  const Vec3 anchor=get(0).centroid;
  Vec3 delta;
  for (std::size_t k=1;k<count;++k) delta+=get(k).centroid-anchor;
  const Vec3 ref=anchor+delta/double(count);
  Vec3 first;
  double sum=0;
  for (std::size_t k=0;k<count;++k) {
    const auto g=get(k);
    const Vec3 d=g.centroid-ref;
    const double v=dot(d,g.normal)*g.area;
    first+=d*v;
    sum+=v;
  }
  // A reversed shell is diagnostic only; keep its signed volume.
  return {sum!=0 ? ref+first*(.75/sum) : ref,sum/3};
}

struct Contact {
  double owner=0, neighbour=0, cosine=1, weight=-1;
  double skew=std::numeric_limits<double>::infinity();
  bool valid() const {return weight>=0 && std::isfinite(skew);}
};
inline Contact measure(const PolyMesh& m,const std::vector<int>& loop,const FaceGeometry& g,
                       Vec3 a,const Vec3* b) {
  Contact q;
  const Vec3 offset=g.centroid-a;
  q.owner=dot(offset,g.normal);
  if (!(g.area>0 && std::isfinite(g.area) && std::isfinite(q.owner))) return q;
  if (!b) {
    if (!(q.owner>0)) return q;
    q.weight=.5; // boundary has no interpolation partner
    q.skew=relative_skew(m,loop,g,offset-g.normal*q.owner,.4*q.owner);
    return q;
  }
  const Vec3 span=*b-a;
  const double length=norm(span);
  q.neighbour=dot(*b-g.centroid,g.normal);
  const double height=q.owner+q.neighbour;
  if (!(length>0 && std::isfinite(length) && std::isfinite(height))) return q;
  // Preserve reversed angles for diagnostics. Never fold a negative support
  // into a plausible interpolation weight, even if the centre span is positive.
  q.cosine=std::clamp(height/length,-1.,1.);
  if (!(q.owner>0 && q.neighbour>0)) return q;
  q.weight=std::min(q.owner,q.neighbour)/height;
  q.skew=relative_skew(m,loop,g,offset-span*(q.owner/height),.2*length);
  return q;
}

struct Stencil {
  std::vector<FaceGeometry> faces;
  std::vector<Vec3> centres;
  std::vector<double> volumes;
  explicit Stencil(const PolyMesh& m): faces(m.faces.size()), centres(m.cells.size()), volumes(m.cells.size()) {
    for (int i=0;i<int(faces.size());++i) update_face(m,i);
    for (int c=0;c<int(centres.size());++c) update_cell(m,c);
  }
  void update_face(const PolyMesh& m,int i) {
    faces[i]=geometry(m,m.faces[i].nodes);
  }
  void update_cell(const PolyMesh& m,int c) {
    const auto& shell=m.cell_faces.at(c);
    const auto x=moment(shell.size(),[&](std::size_t k) {
      const int i=shell[k];
      auto g=faces.at(i);
      if (m.faces[i].owner!=c) g.normal=g.normal*(-1.);
      return g;
    });
    volumes[c]=x.volume;
    centres[c]=x.centre;
  }
  Contact contact(const PolyMesh& m,int i) const {
    const auto& f=m.faces[i];
    return measure(m,f.nodes,faces[i],centres[f.owner],f.neighbour<0?nullptr:&centres[f.neighbour]);
  }
  double skew(const PolyMesh& m,int i) const {return contact(m,i).skew;}
};
}  // namespace meshflow::fv
