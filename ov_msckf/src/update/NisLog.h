/*
 * ugv-copilot (core-libs/state-estimation/openvins): a record of the normalised innovation
 * squared (NIS) at every update's chi2 gate, for a filter consistency check offline.
 * For a consistent filter NIS ~ chi2(dof). Off unless enabled; one log per process (offline
 * runs drive one estimator per process).
 */

#ifndef OV_MSCKF_NIS_LOG_H
#define OV_MSCKF_NIS_LOG_H

#include <array>
#include <atomic>
#include <mutex>
#include <vector>

namespace ov_msckf {

/// One update's NIS at its gate
struct NisRecord {
  double time = 0.0;     ///< the state's time at the update
  double nis = 0.0;      ///< res^T S^-1 res
  int dof = 0;           ///< the residual's size (after the nullspace projection for MSCKF)
  bool accepted = false; ///< passed the gate
};

/// The NIS of every MSCKF feature, SLAM feature update and zero-velocity test
class NisLog {
public:
  enum Kind { MSCKF = 0, SLAM = 1, ZUPT = 2, COUNT = 3 };

  static NisLog &instance() {
    static NisLog log;
    return log;
  }

  /// Turns recording on or off and drops what was recorded
  void set_enabled(bool on) {
    std::lock_guard<std::mutex> lock(mutex_);
    enabled_ = on;
    for (auto &records : records_)
      records.clear();
  }

  bool enabled() const { return enabled_.load(); }

  void record(Kind kind, double time, double nis, int dof, bool accepted) {
    if (!enabled_.load())
      return;
    std::lock_guard<std::mutex> lock(mutex_);
    records_[kind].push_back({time, nis, dof, accepted});
  }

  /// The records of `kind` so far, in order (kept)
  std::vector<NisRecord> get(Kind kind) const {
    std::lock_guard<std::mutex> lock(mutex_);
    return records_[kind];
  }

private:
  NisLog() = default;
  std::atomic<bool> enabled_{false};
  mutable std::mutex mutex_;
  std::array<std::vector<NisRecord>, COUNT> records_;
};

} // namespace ov_msckf

#endif // OV_MSCKF_NIS_LOG_H
