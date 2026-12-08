// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "math/spherical_harmonics.h"

#include <gtest/gtest.h>

#include <cmath>
#include <mfem.hpp>
#include <numbers>

#include "quadrature/gauss_legendre.h"
#include "quadrature/quadrature.h"

// The harmonics under test are real and orthonormal on the unit sphere, keep
// the Condon-Shortley phase, use cos(m * azimuth) for m > 0 and
// sin(|m| * azimuth) for m < 0, and are stored at index l * l + l + m.

namespace nekrt {
namespace {

constexpr double kPi = std::numbers::pi;
// Looser than kExpNearTolerance to allow for round-off in the recurrences.
constexpr double kHarmonicTolerance = 1e-12;

struct Direction {
  double azimuth;
  double cos_polar;
};

// Includes both poles, the equator, and all four azimuthal quadrants.
constexpr Direction kDirections[] = {{0.0, 1.0},    {1.3, -1.0}, {0.0, 0.0},
                                     {0.4, 0.3},    {2.2, -0.7}, {3.9, 0.95},
                                     {5.5, -0.999}, {-1.1, 0.5}};

int NumHarmonics(int L_max) { return (L_max + 1) * (L_max + 1); }

int Index(int l, int m) { return l * l + l + m; }

// Reference value built on the standard library, independent of the
// implementation under test.
double ReferenceHarmonic(int l, int m, const Direction& direction) {
  const int abs_m = std::abs(m);
  const double legendre =
      std::sph_legendre(l, abs_m, std::acos(direction.cos_polar));
  if (m == 0) return legendre;
  const double angle = abs_m * direction.azimuth;
  return std::numbers::sqrt2 * legendre *
         (m > 0 ? std::cos(angle) : std::sin(angle));
}

// ComputeHarmonics() writes out of bounds if the storage is too small, so check
// the size before calling it.
void Compute(SphericalHarmonics& sh, int L_max, const Direction& direction) {
  ASSERT_EQ(sh.harmonics().Size(), NumHarmonics(L_max));
  sh.ComputeHarmonics(direction.azimuth, direction.cos_polar);
}

class SphericalHarmonicsTest : public ::testing::TestWithParam<int> {};

INSTANTIATE_TEST_SUITE_P(Degrees, SphericalHarmonicsTest,
                         ::testing::Values(0, 1, 2, 3, 8, 20));

TEST_P(SphericalHarmonicsTest, HasOneEntryPerDegreeAndOrder) {
  const int L_max = GetParam();
  const SphericalHarmonics sh(L_max);
  EXPECT_EQ(sh.harmonics().Size(), NumHarmonics(L_max));
  EXPECT_EQ(sh.moments().Size(), NumHarmonics(L_max));
}

TEST_P(SphericalHarmonicsTest, MomentsAreZeroAfterConstructionAndReset) {
  const int L_max = GetParam();
  SphericalHarmonics sh(L_max);
  EXPECT_EQ(sh.moments().Normlinf(), 0.0);
  sh.AddToMoment(L_max, -L_max, 2.5);
  ASSERT_NE(sh.moments().Normlinf(), 0.0);
  sh.ResetMoments();
  EXPECT_EQ(sh.moments().Normlinf(), 0.0);
}

// Each call adds to exactly one moment and leaves the harmonics alone.
TEST_P(SphericalHarmonicsTest, AddToMomentAddsToOneMomentOnly) {
  const int L_max = GetParam();
  SphericalHarmonics sh(L_max);
  ASSERT_NO_FATAL_FAILURE(Compute(sh, L_max, kDirections[3]));
  const mfem::Vector harmonics_before = sh.harmonics();

  for (int l = 0; l <= L_max; l++) {
    for (int m = -l; m <= l; m++) {
      sh.AddToMoment(l, m, 1.0 + Index(l, m));
      sh.AddToMoment(l, m, 0.5);
    }
  }

  for (int k = 0; k < NumHarmonics(L_max); k++) {
    EXPECT_DOUBLE_EQ(sh.moments()[k], 1.5 + k) << "k=" << k;
    EXPECT_EQ(sh.harmonics()[k], harmonics_before[k]) << "k=" << k;
  }
}

// With a single unit moment, the expansion is that harmonic.
TEST_P(SphericalHarmonicsTest, DirectSHTOfUnitMomentIsThatHarmonic) {
  const int L_max = GetParam();
  // One expansion per (l, m), each evaluated at every direction: O(L_max^4).
  if (L_max > 8) GTEST_SKIP() << "too slow for L_max = " << L_max;
  for (int l = 0; l <= L_max; l++) {
    for (int m = -l; m <= l; m++) {
      SphericalHarmonics sh(L_max);
      sh.AddToMoment(l, m, 1.0);
      for (const Direction& direction : kDirections) {
        EXPECT_NEAR(sh.DirectSHT(direction.azimuth, direction.cos_polar),
                    ReferenceHarmonic(l, m, direction), kHarmonicTolerance)
            << "l=" << l << ", m=" << m << ", azimuth=" << direction.azimuth
            << ", cos_polar=" << direction.cos_polar;
      }
    }
  }
}

// One object is reused for all directions, so stale state would also show up.
TEST_P(SphericalHarmonicsTest, MatchesStandardLibrary) {
  const int L_max = GetParam();
  SphericalHarmonics sh(L_max);
  for (const Direction& direction : kDirections) {
    ASSERT_NO_FATAL_FAILURE(Compute(sh, L_max, direction));
    for (int l = 0; l <= L_max; l++) {
      for (int m = -l; m <= l; m++) {
        EXPECT_NEAR(sh.harmonics()[Index(l, m)],
                    ReferenceHarmonic(l, m, direction), kHarmonicTolerance)
            << "l=" << l << ", m=" << m << ", azimuth=" << direction.azimuth
            << ", cos_polar=" << direction.cos_polar;
      }
    }
  }
}

// sum_m Y_lm(a) Y_lm(b) = (2l + 1) / (4 pi) * P_l(a . b)
TEST_P(SphericalHarmonicsTest, SatisfiesAdditionTheorem) {
  const int L_max = GetParam();
  SphericalHarmonics first(L_max);
  SphericalHarmonics second(L_max);
  for (const Direction& a : kDirections) {
    for (const Direction& b : kDirections) {
      ASSERT_NO_FATAL_FAILURE(Compute(first, L_max, a));
      ASSERT_NO_FATAL_FAILURE(Compute(second, L_max, b));
      const double sin_product = std::sqrt((1.0 - a.cos_polar * a.cos_polar) *
                                           (1.0 - b.cos_polar * b.cos_polar));
      const double cos_between = std::fmax(
          -1.0,
          std::fmin(1.0, a.cos_polar * b.cos_polar +
                             sin_product * std::cos(a.azimuth - b.azimuth)));
      for (int l = 0; l <= L_max; l++) {
        double sum = 0.0;
        for (int m = -l; m <= l; m++) {
          sum +=
              first.harmonics()[Index(l, m)] * second.harmonics()[Index(l, m)];
        }
        EXPECT_NEAR(sum,
                    (2 * l + 1) / (4.0 * kPi) * std::legendre(l, cos_between),
                    kHarmonicTolerance * (2 * l + 1))
            << "l=" << l;
      }
    }
  }
}

// Gauss-Legendre in cos_polar times equispaced points in azimuth integrates
// every product of two harmonics of degree <= L_max exactly.
TEST_P(SphericalHarmonicsTest, IsOrthonormal) {
  const int L_max = GetParam();
  const int num_harmonics = NumHarmonics(L_max);
  const QuadSet1D polar = GaussLegendre(L_max + 1);
  const int num_azimuth = 2 * L_max + 1;
  const double azimuth_weight = 2.0 * kPi / num_azimuth;

  SphericalHarmonics sh(L_max);
  mfem::DenseMatrix gram(num_harmonics);
  gram = 0.0;
  for (int j = 0; j <= L_max; j++) {
    for (int i = 0; i < num_azimuth; i++) {
      ASSERT_NO_FATAL_FAILURE(
          Compute(sh, L_max, {i * azimuth_weight, polar.nodes[j]}));
      mfem::AddMult_a_VVt(polar.weights[j] * azimuth_weight, sh.harmonics(),
                          gram);
    }
  }

  for (int row = 0; row < num_harmonics; row++) {
    for (int col = 0; col < num_harmonics; col++) {
      EXPECT_NEAR(gram(row, col), row == col ? 1.0 : 0.0, kHarmonicTolerance)
          << "row=" << row << ", col=" << col;
    }
  }
}

}  // namespace
}  // namespace nekrt
