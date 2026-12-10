#include "gtest/gtest.h"

#include "../../include/hermes_utils.hxx"

#include <algorithm>
#include <cmath>

namespace {
/// softFloor without the early return for large value / min
BoutReal softFloorFormula(BoutReal value, BoutReal min) {
  value = std::max(value, 0.0);
  return value + min * std::exp(-value / min);
}
} // namespace

TEST(SoftFloorTest, IdenticalToFormula) {
  // value / min from 0 to 60 in steps of 1e-3 (across the threshold at 40),
  // plus values where exp(-value / min) is subnormal or underflows
  int mismatches = 0;
  for (const BoutReal min : {1e-10, 1e-7, 1e-5, 1e-3, 0.1, 1.0, 1e10}) {
    for (int i = 0; i <= 60000; ++i) {
      const BoutReal value = 1e-3 * i * min;
      if (softFloor(value, min) != softFloorFormula(value, min)) {
        ++mismatches;
      }
    }
    for (const BoutReal r : {512.0, 720.0, 1000.0, 1100.0, 1e6, 1e15}) {
      if (softFloor(r * min, min) != softFloorFormula(r * min, min)) {
        ++mismatches;
      }
    }
  }
  EXPECT_EQ(mismatches, 0);
}

TEST(SoftFloorTest, NegativeValue) { EXPECT_DOUBLE_EQ(softFloor(-1.0, 0.1), 0.1); }
