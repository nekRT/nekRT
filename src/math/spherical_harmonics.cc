// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "math/spherical_harmonics.h"

#include <cmath>
#include <numbers>

#include "utils/errors.h"

namespace nekrt {

SphericalHarmonics::SphericalHarmonics(const size_t L_max)
    : L_max_(static_cast<int>(L_max)),
      recurrence_a_(L_max_ * (L_max_ + 1) / 2),
      recurrence_b_(L_max_ * (L_max_ + 1) / 2),
      moments_((L_max_ + 1) * (L_max_ + 1)),
      harmonics_((L_max_ + 1) * (L_max_ + 1)) {
  moments_ = 0.0;
  harmonics_ = 0.0;

  int k = 0;
  for (int m = 0; m <= L_max_; m++) {
    for (int l = m + 1; l <= L_max_; l++, k++) {
      const double l_squared = static_cast<double>(l) * l;
      const double previous_squared = static_cast<double>(l - 1) * (l - 1);
      const double m_squared = static_cast<double>(m) * m;
      recurrence_a_[k] =
          std::sqrt((4.0 * l_squared - 1.0) / (l_squared - m_squared));
      recurrence_b_[k] = std::sqrt((previous_squared - m_squared) /
                                   (4.0 * previous_squared - 1.0));
    }
  }
}

int SphericalHarmonics::FlatIndex(const int l, const int m) const {
  NEKRT_ASSERT(l >= 0 && l <= L_max_ && m >= -l && m <= l,
               "Degree or order is out of range for this spherical harmonic "
               "expansion.");
  return l * l + l + m;
}

void SphericalHarmonics::ComputeHarmonics(const double azimuth,
                                          const double cos_polar) {
  const double sin_polar = std::sqrt(1.0 - cos_polar * cos_polar);

  // Normalized associated Legendre function with l = m, starting at m = 0.
  double sectoral = 0.5 * std::numbers::inv_sqrtpi;
  int k = 0;

  for (int m = 0; m <= L_max_; m++) {
    if (m > 0) sectoral *= -std::sqrt((2.0 * m + 1.0) / (2.0 * m)) * sin_polar;

    // Real harmonics with m != 0 carry an extra factor of sqrt(2).
    const double scale = m == 0 ? 1.0 : std::numbers::sqrt2;
    const double cos_factor = scale * std::cos(m * azimuth);
    const double sin_factor = scale * std::sin(m * azimuth);

    // Three-term recurrence upward in degree at fixed order.
    double previous = 0.0;
    double current = sectoral;
    for (int l = m; l <= L_max_; l++) {
      if (l > m) {
        const double next = recurrence_a_[k] *
                            (cos_polar * current - recurrence_b_[k] * previous);
        previous = current;
        current = next;
        k++;
      }
      harmonics_[FlatIndex(l, m)] = current * cos_factor;
      if (m > 0) harmonics_[FlatIndex(l, -m)] = current * sin_factor;
    }
  }
}

void SphericalHarmonics::ResetMoments() { moments_ = 0.0; }

double SphericalHarmonics::DirectSHT(const double azimuth,
                                     const double cos_polar) {
  ComputeHarmonics(azimuth, cos_polar);
  double sum = 0.0;
  for (auto l = 0; l <= L_max_; l++) {
    for (auto m = -l; m <= l; m++)
      sum += moments_[FlatIndex(l, m)] * harmonics_[FlatIndex(l, m)];
  }
  return sum;
}

void SphericalHarmonics::AddToMoment(const int l, const int m,
                                     const double value) {
  harmonics_[FlatIndex(l, m)] += value;
}

void SphericalHarmonics::AddValueToMoments(const double value,
                                           const double quadrature_weight,
                                           const double azimuth,
                                           const double cos_polar) {
  ComputeHarmonics(azimuth, cos_polar);
  moments_.Add(quadrature_weight * value, harmonics_);
}

}  // namespace nekrt
