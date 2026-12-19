// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "math/real_spherical_harmonics.h"

#include <cmath>

#include "utils/errors.h"

namespace nekrt {
RealSphericalHarmonics::RealSphericalHarmonics(QuadSet2D& spherical_quad_set,
                                               const int degree)
    : spherical_quad_set_(spherical_quad_set),
      degree_(degree),
      n_harmonics_((degree + 1) * (degree + 1)),
      harmonics_(mfem::DenseMatrix(n_harmonics_, spherical_quad_set.n_nodes)) {
  SetABCoeffs();
  UpdateHarmonics();  // immediately set harmonics on construction
}
void RealSphericalHarmonics::SetABCoeffs() {
  a_coeffs_.SetSize((degree_ + 1) * (degree_ + 2) / 2);
  b_coeffs_.SetSize(a_coeffs_.Size());

  for (auto l = 0; l <= degree_; l++) {
    for (auto m = 0; m <= l; m++) {
      auto flat_index = ALPFlatIndex(l, m);
      double l_sqrd = (double)(l * l);
      double m_sqrd = (double)(m * m);
      a_coeffs_[flat_index] = std::sqrt((4.0 * l_sqrd - 1) / (l_sqrd - m_sqrd));

      double lm1_sqrd = (double)((l - 1) * (l - 1));
      b_coeffs_[flat_index] =
          -std::sqrt((lm1_sqrd - m_sqrd) / (4.0 * lm1_sqrd - 1.0));
    }
  }
}

void RealSphericalHarmonics::UpdateHarmonics() {
  // degree of harmonics is never changed, so we only check the number of
  // ordinates and adjust if needed
  if (harmonics_.NumCols() != spherical_quad_set_.n_nodes) {
    harmonics_ = 0.0;
    harmonics_.SetSize(n_harmonics_, spherical_quad_set_.n_nodes);
  }

  for (auto n = 0; n < spherical_quad_set_.n_nodes; n++) {
    auto associated_legendre_polys = ComputeALPs(n);
    for (auto l = 0; l <= degree_; l++) {
      for (auto m = -l; m <= l; m++) {
        auto current_index = RSHFlatIndex(l, m);
        auto azimuth = GetAzimuthValue(n, spherical_quad_set_);
        if (m > 0) {
          harmonics_(current_index, n) =
              associated_legendre_polys[ALPFlatIndex(l, m)] *
              std::cos((double)m * azimuth);
        } else if (m < 0) {
          harmonics_(current_index, n) =
              associated_legendre_polys[ALPFlatIndex(l, -m)] *
              std::sin((double)(-m) * azimuth);
        } else {
          harmonics_(current_index, n) =
              M_SQRT1_2 * associated_legendre_polys[ALPFlatIndex(l, 0)];
        }
      }
    }
  }
}

mfem::Vector RealSphericalHarmonics::ComputeALPs(const size_t n) {
  // only compute the positive orders
  const auto n_polys = (degree_ + 1) * (degree_ + 2) / 2;
  mfem::Vector associated_legendre_polys(n_polys);

  const double x = GetPolarCosineValue(n, spherical_quad_set_);
  const double y = std::sqrt(1 - x * x);

  double diag = std::sqrt(0.5 * M_1_PI);
  associated_legendre_polys[0] = diag;
  if (degree_ > 0) {
    associated_legendre_polys[ALPFlatIndex(1, 0)] = diag * std::sqrt(3.0) * x;
    diag *= -std::sqrt(1.5) * y;
    associated_legendre_polys[ALPFlatIndex(1, 1)] = diag;

    for (auto l = 2; l <= degree_; l++) {
      associated_legendre_polys[ALPFlatIndex(l, l - 1)] =
          std::sqrt(2.0 * (double)(l - 1) + 3.0) * x * diag;
      diag *= -std::sqrt(1.0 + 0.5 / ((double)l)) * y;
      associated_legendre_polys[ALPFlatIndex(l, l)] = diag;
      for (auto m = l - 2; m >= 0; m--) {
        auto current_index = ALPFlatIndex(l, m);
        associated_legendre_polys[current_index] =
            a_coeffs_[current_index] *
            (x * associated_legendre_polys[ALPFlatIndex(l - 1, m)] +
             b_coeffs_[current_index] *
                 associated_legendre_polys[ALPFlatIndex(l - 2, m)]);
      }
    }
  }
  return associated_legendre_polys;
}

double RealSphericalHarmonics::DirectSphericalHarmonicTransform(
    const mfem::Vector& moments, const size_t n) const {
  NEKRT_ASSERT(moments.Size() <= n_harmonics_,
               "Size of spherical harmonic moments is greater than the number "
               "of harmonics precomputed.");
  double sum = 0.0;
  for (auto i = 0; i < moments.Size(); i++)
    sum += moments[i] * harmonics_(i, n);
  return sum;
}

mfem::Vector RealSphericalHarmonics::GetMomentContribution(
    const mfem::Vector& vals, const size_t n) {
  NEKRT_ASSERT(vals.Size() == harmonics_.NumRows(),
               "Number of values passed to GetMomentContribution does not "
               "match the number of harmonics available.");
  mfem::Vector contribs(harmonics_.NumRows());
  for (auto i = 0; i < harmonics_.NumRows(); i++)
    contribs[i] = vals[i] * harmonics_(i, n);
  return contribs;
}

}  // namespace nekrt
