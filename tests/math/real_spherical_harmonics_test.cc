// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "math/real_spherical_harmonics.h"

#include <gtest/gtest.h>

#include <cmath>
#include <numbers>

#include "../constants.h"
#include "math/legendre_polynomials.h"
#include "quadrature/gauss_legendre.h"
#include "quadrature/quadrature.h"
#include "quadrature/trapezoid.h"

namespace nekrt {
namespace {

// The harmonics are expected to be orthonormal over the unit sphere, to carry
// the Condon-Shortley phase, to use cos(m phi) for m > 0 and sin(|m| phi) for
// m < 0, and to be ordered l * l + l + m. phi is a first-axis (fast) node and
// mu = cos(theta) is a second-axis node.

int NumHarmonics(const int degree) { return (degree + 1) * (degree + 1); }

// Trapezoid in azimuth and Gauss-Legendre in the polar cosine. Tests use
// n_azimuthal != n_polar so that mistakes in indexing the axes show up.
QuadSet2D MakeQuadSet(const int n_azimuthal, const int n_polar) {
  return Create2DQuadSet(Trapezoid(n_azimuthal, 0.0, 2.0 * std::numbers::pi),
                         GaussLegendre(n_polar));
}

double Azimuth(const QuadSet2D& quad_set, const int n) {
  return quad_set.first_axis_nodes[n % quad_set.first_axis_nodes.Size()];
}

double PolarCosine(const QuadSet2D& quad_set, const int n) {
  return quad_set.second_axis_nodes[n / quad_set.first_axis_nodes.Size()];
}

// Value of the single harmonic `index` at ordinate `n`, read back through a
// unit moment vector.
double Harmonic(RealSphericalHarmonics& harmonics, const int degree,
                const int index, const int n) {
  mfem::Vector moments(NumHarmonics(degree));
  moments = 0.0;
  moments[index] = 1.0;
  return harmonics.DirectSphericalHarmonicTransform(moments, n);
}

// Closed forms for l <= 3 in the order l * l + l + m.
mfem::Vector ClosedForms(const double azimuth, const double mu) {
  const double pi = std::numbers::pi;
  const double s = std::sqrt(1.0 - mu * mu);
  const double c1 = std::cos(azimuth);
  const double c2 = std::cos(2.0 * azimuth);
  const double c3 = std::cos(3.0 * azimuth);
  const double s1 = std::sin(azimuth);
  const double s2 = std::sin(2.0 * azimuth);
  const double s3 = std::sin(3.0 * azimuth);

  const double y00 = std::sqrt(1.0 / (4.0 * pi));
  const double y10 = std::sqrt(3.0 / (4.0 * pi)) * mu;
  const double y11 = -std::sqrt(3.0 / (4.0 * pi)) * s;
  const double y20 = std::sqrt(5.0 / (16.0 * pi)) * (3.0 * mu * mu - 1.0);
  const double y21 = -std::sqrt(15.0 / (4.0 * pi)) * s * mu;
  const double y22 = std::sqrt(15.0 / (16.0 * pi)) * s * s;
  const double y30 =
      std::sqrt(7.0 / (16.0 * pi)) * (5.0 * mu * mu * mu - 3.0 * mu);
  const double y31 = -std::sqrt(21.0 / (32.0 * pi)) * s * (5.0 * mu * mu - 1.0);
  const double y32 = std::sqrt(105.0 / (16.0 * pi)) * s * s * mu;
  const double y33 = -std::sqrt(35.0 / (32.0 * pi)) * s * s * s;

  return mfem::Vector{y00,                           // l = 0
                      y11 * s1, y10,      y11 * c1,  // l = 1
                      y22 * s2, y21 * s1, y20,      y21 * c1,
                      y22 * c2,                           // l = 2
                      y33 * s3, y32 * s2, y31 * s1, y30,  // l = 3
                      y31 * c1, y32 * c2, y33 * c3};
}

// Checks every harmonic up to `degree` (at most 3) at every ordinate.
void ExpectClosedForms(RealSphericalHarmonics& harmonics, const int degree,
                       const QuadSet2D& quad_set) {
  for (int n = 0; n < static_cast<int>(quad_set.n_nodes); n++) {
    const mfem::Vector expected =
        ClosedForms(Azimuth(quad_set, n), PolarCosine(quad_set, n));
    for (int i = 0; i < NumHarmonics(degree); i++) {
      EXPECT_NEAR(Harmonic(harmonics, degree, i, n), expected[i],
                  kExpNearTolerance)
          << "harmonic=" << i << " ordinate=" << n;
    }
  }
}

TEST(RealSphericalHarmonics, DegreeZeroIsConstant) {
  QuadSet2D quad_set = MakeQuadSet(5, 3);
  RealSphericalHarmonics harmonics(quad_set, 0);
  const mfem::Vector moments{2.5};
  const double expected = 2.5 / std::sqrt(4.0 * std::numbers::pi);
  for (int n = 0; n < static_cast<int>(quad_set.n_nodes); n++) {
    EXPECT_NEAR(harmonics.DirectSphericalHarmonicTransform(moments, n),
                expected, kExpNearTolerance)
        << "ordinate=" << n;
  }
}

TEST(RealSphericalHarmonics, MatchesClosedFormsThroughDegreeThree) {
  QuadSet2D quad_set = MakeQuadSet(7, 4);
  RealSphericalHarmonics harmonics(quad_set, 3);
  ExpectClosedForms(harmonics, 3, quad_set);
}

TEST(RealSphericalHarmonics, AllowsMoreHarmonicsThanOrdinates) {
  QuadSet2D quad_set = MakeQuadSet(3, 2);  // 6 ordinates, 16 harmonics
  RealSphericalHarmonics harmonics(quad_set, 3);
  ExpectClosedForms(harmonics, 3, quad_set);
}

// 5 polar points are exact through degree 9 in mu, and 10 azimuthal trapezoid
// points are exact through frequency 8, so degree 4 products integrate exactly.
TEST(RealSphericalHarmonics, IsOrthonormalUnderTheQuadrature) {
  const int degree = 4;
  QuadSet2D quad_set = MakeQuadSet(10, 5);
  RealSphericalHarmonics harmonics(quad_set, degree);
  for (int i = 0; i < NumHarmonics(degree); i++) {
    for (int j = 0; j <= i; j++) {
      double integral = 0.0;
      for (int n = 0; n < static_cast<int>(quad_set.n_nodes); n++) {
        integral += quad_set.weights[n] * Harmonic(harmonics, degree, i, n) *
                    Harmonic(harmonics, degree, j, n);
      }
      EXPECT_NEAR(integral, i == j ? 1.0 : 0.0, 1e-13)
          << "i=" << i << " j=" << j;
    }
  }
}

// sum_m Y_lm(a) Y_lm(b) = (2l + 1) / (4 pi) P_l(a . b)
TEST(RealSphericalHarmonics, SatisfiesTheAdditionTheorem) {
  const int degree = 10;
  QuadSet2D quad_set = MakeQuadSet(12, 11);
  RealSphericalHarmonics harmonics(quad_set, degree);
  const int n_nodes = static_cast<int>(quad_set.n_nodes);
  for (int a = 0; a < n_nodes; a += 7) {
    const mfem::Vector omega_a = PolarToRectangular(
        Azimuth(quad_set, a), std::acos(PolarCosine(quad_set, a)));
    for (int b = 0; b < n_nodes; b += 5) {
      const mfem::Vector omega_b = PolarToRectangular(
          Azimuth(quad_set, b), std::acos(PolarCosine(quad_set, b)));
      for (int l = 0; l <= degree; l++) {
        double sum = 0.0;
        for (int i = l * l; i < NumHarmonics(l); i++) {
          sum += Harmonic(harmonics, degree, i, a) *
                 Harmonic(harmonics, degree, i, b);
        }
        EXPECT_NEAR(sum, LegendreExpansionCoefficient(l, omega_a * omega_b),
                    1e-13)
            << "l=" << l << " a=" << a << " b=" << b;
      }
    }
  }
}

// Expanding a set of moments on the ordinates and projecting the result back
// with the quadrature recovers the moments.
TEST(RealSphericalHarmonics, ProjectionRecoversTheMoments) {
  const int degree = 4;
  QuadSet2D quad_set = MakeQuadSet(10, 5);
  RealSphericalHarmonics harmonics(quad_set, degree);
  mfem::Vector moments(NumHarmonics(degree));
  for (int i = 0; i < moments.Size(); i++) moments[i] = std::sin(i + 1.0);

  mfem::Vector recovered(moments.Size());
  recovered = 0.0;
  for (int n = 0; n < static_cast<int>(quad_set.n_nodes); n++) {
    const double value = harmonics.DirectSphericalHarmonicTransform(moments, n);
    for (int i = 0; i < moments.Size(); i++) {
      recovered[i] +=
          quad_set.weights[n] * value * Harmonic(harmonics, degree, i, n);
    }
  }

  for (int i = 0; i < moments.Size(); i++) {
    EXPECT_NEAR(recovered[i], moments[i], 1e-13) << "harmonic=" << i;
  }
}

TEST(RealSphericalHarmonics, UpdateFollowsNewNodesOfTheSameCount) {
  QuadSet2D quad_set = MakeQuadSet(7, 4);
  RealSphericalHarmonics harmonics(quad_set, 3);

  quad_set = MakeQuadSet(4, 7);
  harmonics.UpdateHarmonics();

  ExpectClosedForms(harmonics, 3, quad_set);
}

TEST(RealSphericalHarmonics, UpdateFollowsAChangedNodeCount) {
  QuadSet2D quad_set = MakeQuadSet(7, 4);
  RealSphericalHarmonics harmonics(quad_set, 3);

  quad_set = MakeQuadSet(9, 6);
  harmonics.UpdateHarmonics();
  ExpectClosedForms(harmonics, 3, quad_set);

  quad_set = MakeQuadSet(5, 3);
  harmonics.UpdateHarmonics();
  ExpectClosedForms(harmonics, 3, quad_set);
}

TEST(RealSphericalHarmonics, AccessorMatchesClosedForms) {
  QuadSet2D quad_set = MakeQuadSet(7, 4);
  RealSphericalHarmonics harmonics(quad_set, 3);
  for (int n = 0; n < static_cast<int>(quad_set.n_nodes); n++) {
    const mfem::Vector expected =
        ClosedForms(Azimuth(quad_set, n), PolarCosine(quad_set, n));
    for (int i = 0; i < NumHarmonics(3); i++) {
      const int l = static_cast<int>(std::sqrt(i + 0.5));
      EXPECT_NEAR(harmonics.GetHarmonic(l, i - l * l - l, n), expected[i],
                  kExpNearTolerance)
          << "harmonic=" << i << " ordinate=" << n;
    }
  }
}

// Moments of a lower degree than the harmonics were built with (for example
// scattering source moments when the flux uses a higher degree) are summed
// only over the moments given.
TEST(RealSphericalHarmonics, TransformOfFewerMomentsTruncatesTheSum) {
  QuadSet2D quad_set = MakeQuadSet(7, 4);
  RealSphericalHarmonics harmonics(quad_set, 3);
  const mfem::Vector moments{0.3, -1.2, 0.7, 2.1};  // degree 1
  for (int n = 0; n < static_cast<int>(quad_set.n_nodes); n++) {
    const mfem::Vector expected =
        ClosedForms(Azimuth(quad_set, n), PolarCosine(quad_set, n));
    double expected_sum = 0.0;
    for (int i = 0; i < moments.Size(); i++) {
      expected_sum += moments[i] * expected[i];
    }
    EXPECT_NEAR(harmonics.DirectSphericalHarmonicTransform(moments, n),
                expected_sum, kExpNearTolerance)
        << "ordinate=" << n;
  }
}

}  // namespace
}  // namespace nekrt
