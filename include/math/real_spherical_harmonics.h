// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT
//
// This class is based on the algorithms and formulae presented
// in 10.48550/arXiv.1410.1748.

#ifndef NEKRT_MATH_REAL_SPHERICAL_HARMONICS_H_
#define NEKRT_MATH_REAL_SPHERICAL_HARMONICS_H_

#include <mfem.hpp>

#include "quadrature/quadrature.h"

namespace nekrt {
/**
 * @brief Index into the real spherical harmonics.
 *
 * @param degree Degree
 * @param order Order
 * @return size_t
 */
inline size_t RSHFlatIndex(const int degree, const int order) {
  return order + degree + degree * degree;
}

/**
 * @brief Orthonormal real spherical harmonics \f$Y_{lm}\f$ evaluated at every
 * ordinate of a spherical quadrature set.
 *
 * They include the Condon-Shortley phase, and use \f$\cos(m\varphi)\f$ for
 * \f$m>0\f$ and \f$\sin(|m|\varphi)\f$ for \f$m<0\f$, where \f$\varphi\f$ is
 * the azimuthal angle. Harmonics are ordered by RSHFlatIndex().
 *
 * @note This keeps a reference to the quadrature set, so the set must outlive
 * this object.
 */
class RealSphericalHarmonics {
 public:
  /**
   * @brief Construct a new Real Spherical Harmonics object
   *
   * @param spherical_quad_set Spherical quadrature set
   * @param degree Maximum spherical harmonics degree
   */
  RealSphericalHarmonics(QuadSet2D& spherical_quad_set, const int degree);

  /**
   * @brief Update spherical harmonics by re-evaluating using the quadrature.
   * This method is intended to be called when the quadrature set has changed
   * during a simulation.
   *
   */
  void UpdateHarmonics();

  /**
   * @brief Evaluate the spherical harmonic transform by summing over the given
   * moments and stored harmonics. The harmonics are taken from the column
   * vector containing those evaluated at ordinates corresponding to index n. As
   * indicated, this is a *direct* summation, so the order is
   * \f$\mathcal{O}(n^2)\f$
   *
   * @param moments Spherical harmonics moments
   * @param n Ordinate index
   * @return double
   */
  double DirectSphericalHarmonicTransform(const mfem::Vector& moments,
                                          const size_t n) const;

  /**
   * @brief Get the harmonic of given degree and order evaluated at ordinate n
   *
   * @param degree
   * @param order
   * @param n
   * @return double
   */
  inline double GetHarmonic(const int degree, const int order,
                            const int n) const {
    return harmonics_(RSHFlatIndex(degree, order), n);
  }

  /**
   * @brief Compute and return the contribution of the values to the spherical
   * harmonics moments. For example, the spherical harmonics moments of the
   * angular flux in group g is:
   *
   * \f[
   * \psi_{g,lm}\approx \sum_{n=1}^{N} w_n \psi_{g,n}(\vec{r})Y_{lm}
   * \f]
   *
   * This method thus returns the vector of values
   *
   * \f[
   * \{w_n \psi_{g,n} Y_{00},w_n \psi_{g,n} Y_{1-1},w_n \psi_{g,n} Y_{10}, w_n
   * \psi_{g,n} Y_{11},\ldots \}
   * \f]
   *
   * @param vals
   * @param n
   * @return mfem::Vector
   */
  mfem::Vector GetMomentContribution(const mfem::Vector& vals, const size_t n);

  /**
   * @brief Get the maximum spherical harmonics degree.
   *
   * @return int
   */
  int degree() const { return degree_; }

 private:
  /// @brief Spherical quadrature set. Held as a reference in case the
  /// quadrature set changes mid-simulation.
  QuadSet2D& spherical_quad_set_;

  /// @brief Maximum spherical harmonic degree.
  const int degree_;

  /// @brief Number of spherical harmonic moments in set
  const size_t n_harmonics_;

  /// @brief Spherical harmonics evaluated on the quadrature set.
  mfem::DenseMatrix harmonics_;

  /// @brief \f$a_l^m\f$ coefficients
  mfem::Vector a_coeffs_;

  /// @brief \f$b_l^m\f$ coefficients
  mfem::Vector b_coeffs_;

  /**
   * @brief Set the \f$a_l^m\f$ and \f$b_l^m\f$ coefficients
   *
   */
  void SetABCoeffs();

  /**
   * @brief Index into the associated Legendre polynomials.
   *
   * @param degree Degree
   * @param order Order
   * @return size_t
   */
  inline size_t ALPFlatIndex(const int degree, const int order) {
    return order + (degree * (degree + 1)) / 2;
  }

  /**
   * @brief Compute the associated Legendre polynomials for a given ordinate
   * index "n" from the stored spherical quadrature set. Only values for order
   * >= 0 are computed because the spherical harmonic moments for m < 0 are
   * related to the positive-order polynomials.
   *
   * @param n Index for the spherical quadrature set
   * @return Vector of associated Legendre polynomials evaluated at the ordinate
   * pair.
   */
  mfem::Vector ComputeALPs(const size_t n);
};

}  // namespace nekrt

#endif  // NEKRT_MATH_REAL_SPHERICAL_HARMONICS_H_
