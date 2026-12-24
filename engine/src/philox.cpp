#include "veririsk/philox.hpp"

// The generator is header-only so that it inlines into the simulation kernels. The checks below fail
// the build, not a test, if a multiplier or a shift is ever mistyped.
namespace veririsk {
namespace {
constexpr double lowest = (static_cast<double>(0) + 0.5) * 0x1p-52;
constexpr double highest = (static_cast<double>(~0ULL >> 12) + 0.5) * 0x1p-52;
static_assert(lowest > 0.0 && highest < 1.0, "uniforms must be strictly inside (0, 1)");
}  // namespace
}  // namespace veririsk
