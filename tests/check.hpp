// A very small test harness: CHECK counts, report() prints and gives the exit status.
#pragma once
#include <cstdio>
#include <string>
#include <cstdlib>

namespace testing {
inline long checks = 0, failures = 0;
inline bool check(bool ok, const char* what, const char* file, int line) {
  ++checks;
  if (!ok && ++failures <= 20) std::printf("%s:%d: failed: %s\n", file, line, what);
  return ok;
}
inline int report(const char* name) {
  std::printf("%s: %ld checks, %ld failures\n", name, checks, failures);
  return failures ? 1 : 0;
}
// Scales the size of randomised tests: FACETGRIND_TEST_SCALE=10 runs ten times as many cases.
inline long scaled(long n) {
  const char* s = std::getenv("FACETGRIND_TEST_SCALE");
  double f = s ? std::atof(s) : 1;
  long k = static_cast<long>(static_cast<double>(n) * f);
  return k < 1 ? 1 : k;
}
}  // namespace testing
#define CHECK(x) ::testing::check(static_cast<bool>(x), #x, __FILE__, __LINE__)
#define CHECK_THROWS(x)                                                        \
  do {                                                                         \
    bool threw = false;                                                        \
    try {                                                                      \
      (void)(x);                                                               \
    } catch (const std::exception&) {                                          \
      threw = true;                                                            \
    }                                                                          \
    ::testing::check(threw, #x " should throw", __FILE__, __LINE__);           \
  } while (0)
