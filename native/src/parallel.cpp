#include "meshflow/parallel.hpp"

#include <algorithm>
#include <atomic>
#include <thread>

namespace meshflow {
namespace {
std::atomic<int> g_parallel_threads{1};
thread_local int job_threads = 0;
}

int hardware_threads() {
  const unsigned int detected = std::thread::hardware_concurrency();
  return std::max(1, static_cast<int>(detected));
}

int parallel_threads() {
  return job_threads ? job_threads : g_parallel_threads.load(std::memory_order_relaxed);
}

void set_parallel_threads(int threads) {
  const int limit = hardware_threads();
  const int clamped = std::clamp(threads, 1, limit);
  g_parallel_threads.store(clamped, std::memory_order_relaxed);
}

ScopedParallelThreads::ScopedParallelThreads(int threads) : previous_(job_threads) {
  job_threads = threads > 0 ? std::clamp(threads, 1, hardware_threads()) : parallel_threads();
}

ScopedParallelThreads::~ScopedParallelThreads() { job_threads = previous_; }

}  // namespace meshflow
