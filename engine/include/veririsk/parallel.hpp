// Fork-join over independent blocks, on std::thread only.
//
// Results never depend on the thread count: a block writes only to its own slots, and reductions are
// done afterwards in block order. The library reads OMP_NUM_THREADS so that the Makefile's setting
// works, but does not use OpenMP: that would add libgomp as a runtime dependency, and
// ThreadSanitizer cannot see libgomp's synchronisation, so the race test would be worthless.
#pragma once

#include <cstddef>
#include <functional>

namespace veririsk {

/// 0 restores the default: OMP_NUM_THREADS if set, otherwise the hardware count.
void set_threads(int n);
int threads();

/// Calls fn(begin, end) over [0, n) in chunks of `grain`, dynamically scheduled.
/// The first exception thrown by any chunk is rethrown here.
void parallel_for(std::size_t n, std::size_t grain,
                  const std::function<void(std::size_t, std::size_t)>& fn);

}  // namespace veririsk
