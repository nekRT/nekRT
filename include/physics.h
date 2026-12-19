// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_PHYSICS_H_
#define NEKRT_PHYSICS_H_

#include <mfem.hpp>
#include <vector>

#include "materials/material.h"
#include "math/real_spherical_harmonics.h"

namespace nekrt {

/**
 * @brief Computes the scattering source for a given energy group and ordinate
 * index by performing a direct spherical harmonic transform given the scatter
 * source spherical harmonic moments.
 *
 * @param scatter_source Source vector to overwrite
 * @param source_moments Block vector of all spherical harmonic scattering
 * source moments.
 * @param spherical_harmonics Object of pre-computed spherical harmonics
 * moments.
 * @param group Group
 * @param n Ordinate number
 */
void ConstructScatterSource(mfem::Vector scatter_source,
                            const mfem::BlockVector& source_moments,
                            const RealSphericalHarmonics& spherical_harmonics,
                            const int group, const size_t n);

/**
 * @brief Constructs the isotropic fission source for an energy group on the
 * element-local (L2) nodes:
 *
 * \f[
 * q^g_{fission}[e,j] = \frac{\chi^g_e}{\sqrt{4\pi}k_{eff}}\sum_{g'}
 * \nu\Sigma_{f,e}^{g'}\phi^{g'}_{00}[e,j]
 * \f]
 *
 * Each element uses the cross sections of its own material, so the source is
 * exact at material interfaces.
 *
 * @param flux_moments Field-major H1 flux moments; block
 * `g * n_flux_moments + lm` is moment lm of group g. Only the 00 moments are
 * used.
 * @param element_restriction H1 to element-node (L2 GLL, lexicographic) map
 * @param group Group the source is born into
 * @param k_eff Current k-effective value in simulation
 * @param n_flux_moments Number of flux moments per group, (L_phi + 1)^2
 * @param element_materials Material index of each element
 * @param materials Materials in simulation
 * @param phi00_e Workspace of the L2 size, overwritten
 * @param fission_source L2-sized source vector to overwrite
 */
void ConstructFissionSource(const mfem::BlockVector& flux_moments,
                            const mfem::Operator& element_restriction,
                            const int group, const double k_eff,
                            const int n_flux_moments,
                            const mfem::Array<int>& element_materials,
                            const std::vector<Material>& materials,
                            mfem::Vector& phi00_e,
                            mfem::Vector& fission_source);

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
