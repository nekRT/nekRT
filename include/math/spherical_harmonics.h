// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT
// Copyright (c) IBM Corporation 2014.
// Copyright (c) Mahidol University International College 2014.
//
// This class is based on the work of Limpanuparb and Milthorpe as described in
// their paper, "Associated Legendre Polynomials and Spherical Harmonics
// Computation for Chemistry Applications"
// (https://doi.org/10.48550/arXiv.1410.1748). This publication is accompanied
// by C++ code, https://github.com/milthorpe/spherical-harmonics, which is
// licensed under the Eclipse Public License-v1.0
// (http://www.opensource.org/licenses/eclipse-1.0.php). This code adapts their
// code to the data types used by NekRT.

#ifndef NEKRT_MATH_SPHERICAL_HARMONICS_H_
#define NEKRT_MATH_SPHERICAL_HARMONICS_H_

#include <cstddef>
#include <mfem.hpp>

namespace nekrt {

/**
 * @brief Class defining a spherical harmonic expansion of a function defined on
 * the unit sphere.
 *
 */
class SphericalHarmonics {
 public:
  SphericalHarmonics(const size_t L_max);
  ~SphericalHarmonics();

 private:
  const mfem::Vector A_;
  const mfem::Vector B_;
  mfem::Vector moments_;
  mfem::Vector harmonics_;

  mfem::Vector InitializeA(const size_t L_max);
  mfem::Vector InitializeB(const size_t L_max);
};

}  // namespace nekrt

#endif  // NEKRT_UTILS_SPHERICAL_HARMONICS_H_
