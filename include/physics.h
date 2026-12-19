// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_PHYSICS_H_
#define NEKRT_PHYSICS_H_

#include <mfem.hpp>

#include "materials/material.h"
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

/**
 * @brief Constructs the fission source vector for a particular energy group.
 *
 * @param flux_moments Block vector of all spherical harmonic flux moments. Only
 * the 00 moment will be used.
 * @param group Group
 * @param k_eff Current k-effective value in simulation
 * @param material Material
 * @return mfem::Vector
 */
mfem::Vector ConstructFissionSource(const mfem::BlockVector& flux_moments,
                                    const int group, const double k_eff,
                                    const Material& material);

void UpdateFluxMoments(mfem::BlockVector& flux_moments, const int n,
                       const int group, const RealSphericalHarmonics& rsh,
                       const QuadSet2D& spherical_quad_set,
                       const mfem::Vector& angular_flux);

void UpdateScatterMoments(mfem::BlockVector& flux_moments, const int n,
                          const int group, const RealSphericalHarmonics& rsh,
                          const QuadSet2D& spherical_quad_set,
                          const mfem::Vector& angular_flux);
}  // namespace nekrt

#endif  // NEKRT_PHYSICS_H_
