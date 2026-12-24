// A test harness in fifty lines, so that the tests need nothing but the standard library.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace check {

struct Case {
    const char* name;
    std::function<void()> body;
};
inline std::vector<Case>& cases() {
    static std::vector<Case> c;
    return c;
}
inline int& failures() {
    static int n = 0;
    return n;
}
inline long& checks() {
    static long n = 0;
    return n;
}
struct Register {
    Register(const char* name, std::function<void()> body) { cases().push_back({name, std::move(body)}); }
};
inline void report(bool ok, const char* file, int line, const std::string& what) {
    ++checks();
    if (ok) return;
    if (++failures() <= 25) std::printf("%s:%d: %s\n", file, line, what.c_str());
}
inline std::string pair_text(const char* expr, double got, double want) {
    char buf[320];
    std::snprintf(buf, sizeof buf, "%s: got %.17g, expected %.17g (relative %.2g)", expr, got, want,
                  std::abs(got - want) / std::max(std::abs(want), 1e-300));
    return buf;
}
inline int run_all() {
    for (const Case& c : cases()) {
        const int before = failures();
        try {
            c.body();
        } catch (const std::exception& e) {
            report(false, c.name, 0, std::string("unexpected exception: ") + e.what());
        }
        std::printf("%s  %s\n", failures() == before ? "ok  " : "FAIL", c.name);
    }
    std::printf("%ld checks, %d failures\n", checks(), failures());
    return failures() == 0 ? 0 : 1;
}

}  // namespace check

#define CHECK_JOIN2(a, b) a##b
#define CHECK_JOIN(a, b) CHECK_JOIN2(a, b)
#define TEST(name)                                                                           \
    static void CHECK_JOIN(test_, __LINE__)();                                               \
    static const check::Register CHECK_JOIN(reg_, __LINE__)(name, CHECK_JOIN(test_, __LINE__)); \
    static void CHECK_JOIN(test_, __LINE__)()
#define CHECK(expr) check::report(static_cast<bool>(expr), __FILE__, __LINE__, #expr)
/// |got - want| <= abs + rel |want|
#define NEAR(got, want, rel, abs_)                                                          \
    do {                                                                                    \
        const double g_ = (got), w_ = (want);                                               \
        check::report(std::abs(g_ - w_) <= (abs_) + (rel) * std::abs(w_), __FILE__, __LINE__, \
                      check::pair_text(#got, g_, w_));                                      \
    } while (false)
#define THROWS(type, ...)                                             \
    do {                                                               \
        bool caught_ = false;                                          \
        try {                                                          \
            (void)(__VA_ARGS__);                                       \
        } catch (const type&) {                                        \
            caught_ = true;                                            \
        }                                                              \
        check::report(caught_, __FILE__, __LINE__, #__VA_ARGS__ " did not throw " #type); \
    } while (false)
