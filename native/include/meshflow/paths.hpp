#pragma once
#include <filesystem>
#include <string>

namespace meshflow {
// JSON, OCCT and Qt exchange UTF-8; filesystem paths are UTF-16 on Windows.
inline std::string utf8(const std::filesystem::path& path) {
  const auto bytes=path.u8string();
  return {reinterpret_cast<const char*>(bytes.data()),bytes.size()};
}
inline std::filesystem::path from_utf8(const std::string& value) {
  return std::filesystem::path(std::u8string(value.begin(),value.end()));
}
} // namespace meshflow
