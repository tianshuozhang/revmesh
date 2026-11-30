// RevMesh L2/orchestration — pipeline stage contract + Pipeline runner
// (DEVELOPMENT.md §4.2: plain virtual interface, BlockSet as pipeline
// currency; metrics collected per stage for benchmark segmentation).
#pragma once

#include <chrono>
#include <cstdint>
#include <memory>
#include <vector>

#include "core/block/block.hpp"
#include "core/orchestration/config.hpp"
#include "core/orchestration/status.hpp"
#include "core/topology/blockset.hpp"

namespace revmesh {
namespace orchestration {

/// Per-stage metrics (DEVELOPMENT §4.2: stage_metrics for benchmark
/// segmentation; fixed-field struct — no map allocation on hot paths).
struct StageMetrics {
  double elapsedMs = 0.0;     // wall time [ms]
  int64_t cellCount = 0;     // cells produced/consumed [dimensionless]
  int64_t nodeCount = 0;     // nodes produced/consumed [dimensionless]
};

/// Input contract of every stage (DEVELOPMENT §4.2).
struct StageInput {
  const Config& cfg;  // read-only pipeline configuration
  topology::BlockSet& blocks; // the pipeline currency (read/write)
};

/// Output contract of every stage.
struct StageOutput {
  Status status = Status::kOk; // explicit success/failure (§4.4)
  StageMetrics metrics;        // machine-readable stage telemetry
};

/// Plain virtual stage interface (§4.2 review decision: no CRTP).
class PipelineStage {
public:
  virtual ~PipelineStage() = default;

  /// @brief execute this stage on the pipeline currency.
  /// @param in config + block set to operate on
  /// @returns explicit StageOutput (never throws, §4.6.2)
  virtual StageOutput run(StageInput& in) = 0;

  /// @returns the stage name (for CLI/test reporting) [dimensionless]
  virtual const char* name() const noexcept = 0;
};

/// Sequential pipeline: holds a Config, runs registered stages in order.
class Pipeline {
public:
  /// @param cfg configuration owned by this pipeline for its lifetime
  explicit Pipeline(const Config& cfg) : cfg_(cfg) {}

  /// @brief register a stage to run after the already-registered ones.
  /// @param stage heap-owned stage (Pipeline owns it via unique_ptr)
  /// @post the stage runs last on the next run() call
  void addStage(std::unique_ptr<PipelineStage> stage) {
    stages_.push_back(std::move(stage));
  }

  /// @brief run all registered stages in order.
  /// @param blocks the pipeline currency (mutated by stages)
  /// @param metricsPerStage optional sink receiving each stage's metrics
  ///        in execution order (may be null)
  /// @returns kOk if every stage returned kOk; otherwise the first
  ///          failing stage's Status (explicit failure, §4.4)
  Status run(topology::BlockSet& blocks,
             std::vector<StageMetrics>* metricsPerStage = nullptr) {
    if (metricsPerStage != nullptr) {
      metricsPerStage->clear();
      // one-time reserve outside stage execution; stages never allocate
      // inside their hot loops (§4.6.3.5)
      metricsPerStage->reserve(stages_.size());
    }
    for (std::unique_ptr<PipelineStage>& stage : stages_) {
      StageInput in{cfg_, blocks};
      const auto t0 = std::chrono::steady_clock::now();
      StageOutput out = stage->run(in);
      const auto t1 = std::chrono::steady_clock::now();
      // chrono duration -> double milliseconds [ms]
      out.metrics.elapsedMs =
          std::chrono::duration<double, std::milli>(t1 - t0).count();
      if (metricsPerStage != nullptr) {
        metricsPerStage->push_back(out.metrics);
      }
      if (out.status != Status::kOk) {
        return out.status; // explicit first-failure propagation (§4.4)
      }
    }
    return Status::kOk;
  }

  /// @returns the number of registered stages [dimensionless]
  std::size_t stageCount() const noexcept { return stages_.size(); }

private:
  Config cfg_; // owned copy (single source of truth for all stages)
  std::vector<std::unique_ptr<PipelineStage>> stages_;
};

} // namespace orchestration
} // namespace revmesh
