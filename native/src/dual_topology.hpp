#pragma once
#include <algorithm>
#include <stdexcept>
#include <utility>

#include "meshflow/mesh.hpp"

namespace meshflow::dual_topology {
using Edge = std::pair<int, int>;
using Links = std::vector<Edge>;

// Walk topological adjacency rather than sorting projected points by angle: the
// dual faces of a skew tetrahedral mesh need not be planar or convex.
inline std::vector<int> take_chain(Links& links) {
  std::vector<int> chain{links.back().first, links.back().second};
  links.pop_back();
  for (int pass = 0; pass < 2; ++pass) {
    while (chain.front() != chain.back()) {
      const auto it = std::find_if(links.begin(), links.end(), [&](const Edge& edge) {
        return edge.first == chain.back() || edge.second == chain.back();
      });
      if (it == links.end()) break;
      chain.push_back(it->first == chain.back() ? it->second : it->first);
      *it = links.back();
      links.pop_back();
    }
    std::reverse(chain.begin(), chain.end());
  }
  return chain;
}

inline void add_face(Cell& cell, const std::vector<int>& loop) {
  std::vector<int> key = loop;
  std::sort(key.begin(), key.end());
  if (loop.size() < 3 || std::adjacent_find(key.begin(), key.end()) != key.end())
    throw std::invalid_argument("对偶面顶点退化，请检查原始四面体网格");
  cell.faces.push_back(loop);
  cell.nodes.insert(cell.nodes.end(), loop.begin(), loop.end());
}
}  // namespace meshflow::dual_topology
