// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_PHYSICS_H_
#define NEKRT_PHYSICS_H_

#include <mfem.hpp>

#include "math/real_spherical_harmonics.h"

namespace nekrt {
/**
 * @brief Constructs the scatter source vector for a particular energy group,
 * \f$\vec{q}_{scatter}^g\f$, using the stored scatter source moments.
 *
 * @param source_moments Block vector of all spherical harmonic scattering
 * source moments.
 * @param spherical_harmonics Object of pre-computed spherical harmonics
 * moments.
 * @param group Group
 * @param n Ordinate number
 * @return mfem::Vector
 */
mfem::Vector ConstructScatterSource(
    const mfem::BlockVector& source_moments,
    const RealSphericalHarmonics& spherical_harmonics, const int group,
    const size_t n);

mfem::Vector ConstructFissionSource(const mfem::BlockVector& flux_moments,
                                    const int group, const double k_eff);
}  // namespace nekrt

#endif  // NEKRT_PHYSICS_H_
