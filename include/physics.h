// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_PHYSICS_H_
#define NEKRT_PHYSICS_H_

#include <mfem.hpp>
#include <vector>

#include "materials/material_bank.h"
#include "math/real_spherical_harmonics.h"
#include "sources/source.h"

namespace nekrt {

/**
 * @brief Computes the scattering source for a given energy group and ordinate
 * index by performing a direct spherical harmonic transform given the scatter
 * source spherical harmonic moments:
 * \f$q_n^g = \sum_{l=0}^{L_q}\sum_{m=-l}^{l} q^g_{lm}
 * Y_{lm}(\hat{\Omega}_n)\f$.
 *
 * @param scatter_source Element-local (L2) source vector to overwrite
 * @param source_moments Field-major scattering source moments; block
 * `g * (degree + 1)^2 + RSHFlatIndex(l, m)` is moment lm of group g.
 * @param spherical_harmonics Object of pre-computed spherical harmonics
 * moments.
 * @param group Group
 * @param n Ordinate number
 * @param degree Scattering source expansion degree, \f$L_q\f$
 */
void ConstructScatterSource(mfem::Vector& scatter_source,
                            const mfem::BlockVector& source_moments,
                            const RealSphericalHarmonics& spherical_harmonics,
                            const int group, const size_t n, const int degree);

/**
 * @brief Constructs the isotropic fission production term. Since only the chi
 * value changes per energy group, we precompute the values:
 *
 * \f[
 * q^g_{fission}[e,j] = \frac{1}{\sqrt{4\pi}} \sum_{g'}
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
 * @param n_flux_moments Number of flux moments per group, (L_phi + 1)^2
 * @param element_materials Material index of each element
 * @param material_bank Material bank for simulation
 * @param phi00_e Workspace of the L2 size, overwritten
 * @param fission_production L2-sized production vector to overwrite
 */
void ConstructFissionProduction(const mfem::BlockVector& flux_moments,
                                const mfem::Operator& element_restriction,
                                const int n_flux_moments,
                                const mfem::Array<int>& element_materials,
                                const MaterialBank& material_bank,
                                mfem::Vector& phi00_e,
                                mfem::Vector& fission_production);

/**
 * @brief Constructs the isotropic fission source for an energy group on the
 * element-local (L2) nodes:
 *
 * \f[
 * q^g_{fission}[e,j] = \frac{\chi^g_e}{k_{eff}}\sum_{g'}
 * \nu\Sigma_{f,e}^{g'}\phi^{g'}_{00}[e,j]
 * \f]
 *
 * Each element uses the cross sections of its own material, so the source is
 * exact at material interfaces. Note that the terms in the sum have been
 * precomputed using ConstructFissionProduction.
 *
 * @param fission_production Vector of total fission production
 * @param group Energy group the source is born into
 * @param k_eff Current k-effective value in the simulation
 * @param element_materials Material index of each element
 * @param material_bank Material bank for simulation
 * @param fission_source L2-size source vector to overwrite
 */
void ConstructFissionSource(const mfem::Vector& fission_production,
                            const int group, const double k_eff,
                            const mfem::Array<int>& element_materials,
                            const MaterialBank& material_bank,
                            mfem::Vector& fission_source);

/**
 * @brief Construct the block vector of independent sources for each element.
 *
 * @param n_groups Number of energy groups
 * @param element_ind_sources Array of independent source indices for each
 * element
 * @param ind_sources Vector of independent sources in simulation
 * @param ind_source_vector Block vector to be modified
 */
void ConstructIndependentSource(const int n_groups,
                                const mfem::Array<int>& element_ind_sources,
                                const std::vector<Source>& ind_sources,
                                mfem::BlockVector& ind_source_vector);

/**
 * @brief Adds the contribution of ordinate n to the flux moments of a group
 * (Eq. 2.11): \f$\phi^g_{lm} \mathrel{+}= w_n \psi^g_n
 * Y_{lm}(\hat{\Omega}_n)\f$ for \f$l \le L_\phi\f$.
 *
 * @param flux_moments Field-major H1 flux moments; block
 * `g * (degree + 1)^2 + RSHFlatIndex(l, m)` is moment lm of group g.
 * @param n Ordinate number
 * @param group Group of the angular flux
 * @param rsh Pre-computed spherical harmonics
 * @param spherical_quad_set Spherical quadrature set
 * @param angular_flux H1 angular flux of the group along ordinate n
 * @param degree Flux expansion degree, \f$L_\phi\f$
 */
void UpdateFluxMoments(mfem::BlockVector& flux_moments, const int n,
                       const int group, const RealSphericalHarmonics& rsh,
                       const QuadSet2D& spherical_quad_set,
                       const mfem::Vector& angular_flux, const int degree);

/**
 * @brief Adds the contribution of ordinate n in group g to the scattering
 * source moments of every group g':
 * \f$q^{g'}_{lm}[e,j] \mathrel{+}= w_n \Sigma_{s,l,e}^{g\to g'}
 * \psi^g_n[e,j] Y_{lm}(\hat{\Omega}_n)\f$ for \f$l \le L_q\f$. Each element
 * uses its own material, and \f$\Sigma_{s,l}\f$ is zero past a material's
 * stored Legendre moments.
 *
 * @param scatter_moments Field-major element-local (L2) scattering source
 * moments; block `g * (degree + 1)^2 + RSHFlatIndex(l, m)`.
 * @param n Ordinate number
 * @param group Group of the angular flux (scattered from)
 * @param rsh Pre-computed spherical harmonics
 * @param spherical_quad_set Spherical quadrature set
 * @param angular_flux_e Angular flux of the group along ordinate n on the
 * element-local (L2) nodes
 * @param degree Scattering source expansion degree, \f$L_q\f$
 * @param element_materials Material index of each element
 * @param material_bank Material bank for simulation
 */
void UpdateScatterMoments(mfem::BlockVector& scatter_moments, const int n,
                          const int group, const RealSphericalHarmonics& rsh,
                          const QuadSet2D& spherical_quad_set,
                          const mfem::Vector& angular_flux_e, const int degree,
                          const mfem::Array<int>& element_materials,
                          const MaterialBank& material_bank);
}  // namespace nekrt

#endif  // NEKRT_PHYSICS_H_
