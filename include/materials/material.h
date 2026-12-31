// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_MATERIALS_MATERIAL_H_
#define NEKRT_MATERIALS_MATERIAL_H_

#include <mfem.hpp>
#include <vector>

namespace nekrt {

struct Region;

/**
 * @brief Struct to hold material information such as cross sections.
 *
 */
struct Material {
  /// @brief Group-wise total cross sections in 1/cm
  std::vector<double> total_xs;

  /// @brief Legendre scattering moments stored in a flattened array. The order
  /// is stored s.t. the values are indexed with [moment number][from energy
  /// group][to energy group]. Values should indexed using GetScatterMoment().
  /// Legendre moments are in 1/cm.
  std::vector<double> scatter_moments;

  /// Number of neutrons born on average via fission per energy group.
  std::vector<double> nu;

  /// Group-wise fission cross sections in 1/cm
  std::vector<double> fission_xs;

  /// \f$\chi\f$, the fraction of the number of neutrons born into an energy
  /// group. Values are stored as a vector in *increasing* energy group.
  std::vector<double> chis;

  /// @brief Number of Legendre moments in scattering matrix.
  int n_legendre_moments = 0;
};

/**
 * @brief Get the Scatter moment from the flattened vector of moments within a
 * material. Values are stored as a vector in the Material object with 3D
 * indexing [moment number][from energy group][to energy group].
 *
 * @param moment_number Legendre moment number
 * @param from_energy_group Scatter from energy group
 * @param to_energy_group Scatter into energy group
 * @param material Material
 * @param n_energy_groups Number of energy groups in simulation
 * @return double
 */
inline double GetScatterMoment(const int moment_number,
                               const int from_energy_group,
                               const int to_energy_group,
                               const Material& material,
                               const int n_energy_groups) {
  return material
      .scatter_moments[moment_number * n_energy_groups * n_energy_groups +
                       from_energy_group * n_energy_groups + to_energy_group];
}

/**
 * @brief Get the value of \f$\nu\Sigma_f\f$ for group g. Note that the groups
 * use zero-based indexing!!! Returns 0.0 if material is non-fissioning.
 *
 * @param group
 * @param material
 * @return double
 */
inline double GetNuSigmaF(const int group, const Material& material) {
  if (material.nu.empty()) return 0.0;
  if (material.fission_xs.empty()) return 0.0;  // this is redundant...
  return material.nu.at(group) * material.fission_xs.at(group);
}

/**
 * @brief Get the value of \f$\chi\f$ for group g. Note that the groups
 * use zero-based indexing!!! Returns 0.0 if material is non-fissioning.
 *
 * @param group
 * @param material
 * @return double
 */
inline double GetChi(const int group, const Material& material) {
  if (material.chis.empty()) return 0.0;
  return material.chis.at(group);
}

/**
 * @brief Whether the material can produce fission neutrons, i.e.
 * \f$\nu\Sigma_f^g > 0\f$ for some group g.
 *
 * @param material Material
 * @return true if any group has a nonzero nu-fission cross section
 */
inline bool IsFissile(const Material& material) {
  for (std::size_t g = 0; g < material.total_xs.size(); g++) {
    if (GetNuSigmaF(static_cast<int>(g), material) > 0.0) return true;
  }
  return false;
}

/**
 * @brief Creates an array mapping each element to the ID of its material.
 *
 * @param element_regions Array of regions for each element
 * @param regions Regions in simulation
 * @return Material index of each element, the same size as `element_regions`.
 */
mfem::Array<int> CreateElementMaterials(const mfem::Array<int>& element_regions,
                                        const std::vector<Region>& regions);

}  // namespace nekrt

#endif  // NEKRT_MATERIALS_MATERIAL_H_
