// 网格生成并行线程数全局设置：GUI 工具栏、配方与后端共享。
#pragma once

namespace meshflow {

// 返回逻辑核心数（至少 1）。
int hardware_threads();
// 当前网格生成使用的线程数（默认 1，保持既有确定性行为）。
int parallel_threads();
// 设置线程数；自动夹取到 [1, max(1, hardware_threads())]。
void set_parallel_threads(int threads);

// Capture the budget in this job only. Nested calls inherit it; unrelated jobs do not.
class ScopedParallelThreads {
 public:
  explicit ScopedParallelThreads(int threads);
  ~ScopedParallelThreads();
  ScopedParallelThreads(const ScopedParallelThreads&) = delete;
  ScopedParallelThreads& operator=(const ScopedParallelThreads&) = delete;

 private:
  int previous_ = 0;
};

}  // namespace meshflow
