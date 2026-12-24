// 轻量三维均匀网格空间哈希：用于近邻/重合查询，避免 O(N×M) 全量比较。
#pragma once

#include <cstddef>
#include <cstdint>

namespace meshflow::detail {

struct GridKey {
  long long x = 0;
  long long y = 0;
  long long z = 0;
  bool operator==(const GridKey&) const = default;
};

struct GridKeyHash {
  std::size_t operator()(const GridKey& key) const noexcept {
    std::uint64_t hash = static_cast<std::uint64_t>(key.x) * 0x9e3779b97f4a7c15ULL;
    hash ^= static_cast<std::uint64_t>(key.y) * 0xc2b2ae3d27d4eb4fULL + (hash << 6) + (hash >> 2);
    hash ^= static_cast<std::uint64_t>(key.z) * 0x165667b19e3779f9ULL + (hash << 6) + (hash >> 2);
    return static_cast<std::size_t>(hash ^ (hash >> 32));
  }
};

}  // namespace meshflow::detail
