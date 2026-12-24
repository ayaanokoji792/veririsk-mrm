#include "veririsk/kernels.hpp"

#include <cstdlib>
#include <cstring>

#include "veririsk/types.hpp"

namespace veririsk {
namespace isa_baseline {
extern const Kernels kTable;
}
namespace isa_avx2 {
extern const Kernels kTable;
}
namespace isa_avx512 {
extern const Kernels kTable;
}

const Kernels* kernels_named(const char* name) {
#if defined(__x86_64__)
    __builtin_cpu_init();
    if (std::strcmp(name, "avx512") == 0 && __builtin_cpu_supports("avx512f") &&
        __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("avx512vl") &&
        __builtin_cpu_supports("avx512bw"))
        return &isa_avx512::kTable;
    if (std::strcmp(name, "avx2") == 0 && __builtin_cpu_supports("avx2")) return &isa_avx2::kTable;
#endif
    if (std::strcmp(name, "baseline") == 0) return &isa_baseline::kTable;
    return nullptr;
}

const Kernels& kernels() {
    static const Kernels* const chosen = [] {
        if (const char* want = std::getenv("VERIRISK_ISA")) {
            const Kernels* k = kernels_named(want);
            if (k == nullptr) throw InputError("VERIRISK_ISA: unknown or unsupported here: " + std::string(want));
            return k;
        }
        for (const char* name : {"avx512", "avx2"})
            if (const Kernels* k = kernels_named(name)) return k;
        return kernels_named("baseline");
    }();
    return *chosen;
}

}  // namespace veririsk
