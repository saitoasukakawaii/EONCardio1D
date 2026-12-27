#pragma once
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>

namespace eon::cardio1d::legacy {
// Only planning and destruction use the lock shared with SmallTree.
// Each vessel executes its own immutable plans on private buffers.
inline std::mutex& plannerMutex() {
    static std::mutex mutex;
    return mutex;
}

// Zero-latency convolution. The short head, including implicit lag zero,
// remains in the boundary solver. This object contributes only the tail.
class TreeHistory {
public:
    static constexpr int firstLag = 128;
    virtual ~TreeHistory() = default;
    virtual double current() const noexcept = 0;
    virtual void commit(std::span<const double> pressure, int slot, std::uint64_t step) noexcept = 0;
};

std::unique_ptr<TreeHistory> makeTreeHistory(std::span<const double> kernel);
} // namespace eon::cardio1d::legacy
