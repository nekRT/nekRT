// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_MATH_SPHERICAL_HARMONICS_H_
#define NEKRT_MATH_SPHERICAL_HARMONICS_H_

#include <cstddef>
#include <mfem.hpp>

namespace nekrt {

/**
 * @brief Class defining a spherical harmonic expansion of a function defined on
 * the unit sphere.
 *
 * The harmonics are real, orthonormal on the unit sphere, and include the
 * Condon-Shortley phase. Order m > 0 varies as cos(m * azimuth) and order m < 0
 * as sin(|m| * azimuth). Degree l and order m are stored at index
 * l * l + l + m.
 *
 * See NIST DLMF sections 14.10 and 14.30 (https://dlmf.nist.gov/14) for the
 * definitions and recurrence relations. For background on their efficient
 * evaluation, see Limpanuparb and Milthorpe,
 * https://doi.org/10.48550/arXiv.1410.1748.
 */
class SphericalHarmonics {
 public:
  /**
   * @brief Construct a new Spherical Harmonics object.
   *
   * @param L_max Maximum degree of spherical harmonic expansion.
   */
  explicit SphericalHarmonics(const size_t L_max);

  /**
   * @brief Computes the spherical harmonics at the given azimuthal angle and
   * cosine of polar angle. The results are available from harmonics().
   *
   * @param azimuth Azimuthal angle
   * @param cos_polar Cosine of polar angle
   */
  void ComputeHarmonics(const double azimuth, const double cos_polar);

  /**
   * @brief Sets value of all spherical harmonic moments to 0.
   *
   */
  void ResetMoments();

  /**
   * @brief Real spherical harmonics from the last call to ComputeHarmonics().
   *
   * @return const mfem::Vector&
   */
  const mfem::Vector& harmonics() const { return harmonics_; }

  /**
   * @brief Spherical harmonic moments.
   *
   * @return const mfem::Vector&
   */
  const mfem::Vector& moments() const { return moments_; }

  /**
   * @brief Evaluate the expanded function at a given point on the unit sphere
   * using a direction summation:
   *
   * \f[
   * f(\Omega)\approx \sum_{l=0}^{L_{max}}\sum_{m=-l}^{l}f_{lm}Y_{lm}(\Omega)
   * \f]
   *
   * @param azimuth Azimuthal angle
   * @param cos_polar Cosine of polar angle
   * @return double
   */
  double DirectSHT(const double azimuth, const double cos_polar);

  /**
   * @brief Add a given value to the l,m spherical harmonic moment.
   *
   * @param l Degree
   * @param m Order
   * @param value Value to be added
   */
  void AddToMoment(const int l, const int m, const double value);

  /**
   * @brief Adds a single value contribution to the spherical harmonics moments.
   * For example, for a degree-2 expansion, we have:
   *
   * \f[
   * \begin{aligned}
   * &f_{00}&=&w_1f(\Omega_1)+Y_{00}(\Omega_1)+w_2f(\Omega_2)+Y_{00}(\Omega_2)+w_3f(\Omega_3)+Y_{00}(\Omega_3)
   * \\
   * &f_{1-1}&=&w_1f(\Omega_1)+Y_{1-1}(\Omega_1)+w_2f(\Omega_2)+Y_{1-1}(\Omega_2)+w_3f(\Omega_3)+Y_{1-1}(\Omega_3)
   * \\
   * &f_{10}&=&w_1f(\Omega_1)+Y_{10}(\Omega_1)+w_2f(\Omega_2)+Y_{10}(\Omega_2)+w_3f(\Omega_3)+Y_{10}(\Omega_3)
   * \\
   * &f_{11}&=&w_1f(\Omega_1)+Y_{11}(\Omega_1)+w_2f(\Omega_2)+Y_{11}(\Omega_2)+w_3f(\Omega_3)+Y_{11}(\Omega_3)
   * \end{aligned}
   * \f]
   *
   * This function adds the \f$w_i f(\Omega_i)\f$ contribution.
   *
   * @param value Function value to add
   * @param quadrature_weight Quadrature weight
   * @param azimuth Azimuthal angle
   * @param cos_polar Polar cosine
   */
  void AddValueToMoments(const double value, const double quadrature_weight,
                         const double azimuth, const double cos_polar);

 private:
  /// @brief Maximum spherical harmonic degree
  const int L_max_;

  /// @brief Recurrence coefficients for each (l, m) with l > m >= 0, stored in
  /// the order that ComputeHarmonics() visits them: by m, then by l.
  mfem::Vector recurrence_a_;

  /// @brief Second set of recurrence coefficients, stored like recurrence_a_.
  mfem::Vector recurrence_b_;

  /// @brief Spherical harmonic moments
  mfem::Vector moments_;

  /// @brief Real spherical harmonics evaluated for a given direction.
  mfem::Vector harmonics_;

  /**
   * @brief Compute the index into a flattened array of spherical harmonics.
   *
   * @param l Degree
   * @param m Order, from -l to l
   * @return int
   */
  int FlatIndex(const int l, const int m) const;
};

}  // namespace nekrt

#endif  // NEKRT_MATH_SPHERICAL_HARMONICS_H_
