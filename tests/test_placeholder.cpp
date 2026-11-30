// Minimal gtest-style test harness without third-party dependencies.
// Real tests arrive with TP-1..; this file proves the CTest pipeline works.
#include <cstdio>

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

int main() {
  RM_EXPECT(1 == 1);
  std::printf("test_placeholder: 1 assertion passed\n");
  return 0;
}
