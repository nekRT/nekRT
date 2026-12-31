// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "physics.h"

#include <cmath>

#include "materials/material.h"
#include "materials/material_bank.h"
#include "math/real_spherical_harmonics.h"
#include "quadrature/quadrature.h"
#include "utils/constants.h"
#include "utils/enums.h"
#include "utils/errors.h"

namespace nekrt {
void ConstructScatterSource(mfem::Vector& scatter_source,
                            const mfem::BlockVector& source_moments,
                            const RealSphericalHarmonics& spherical_harmonics,
                            const int group, const size_t n, const int degree) {
  const int n_moments = (degree + 1) * (degree + 1);
  scatter_source = 0.0;
  for (auto l = 0; l <= degree; l++) {
    for (auto m = -l; m <= l; m++) {
      const int lm = static_cast<int>(RSHFlatIndex(l, m));
      scatter_source.Add(
          spherical_harmonics.GetHarmonic(l, m, static_cast<int>(n)),
          source_moments.GetBlock(group * n_moments + lm));
    }
  }
}

void ConstructFissionProduction(const mfem::BlockVector& flux_moments,
                                const mfem::Operator& element_restriction,
                                const int n_flux_moments,
                                const mfem::Array<int>& element_materials,
                                const MaterialBank& material_bank,
                                mfem::Vector& phi00_e,
                                mfem::Vector& fission_production) {
  const int n_groups = material_bank.n_groups();
  const int n_elements = element_materials.Size();
  const int nodes_per_element = fission_production.Size() / n_elements;
  const double front_coeff = 1.0 / std::sqrt(4.0 * M_PI);

  fission_production = 0.0;
  for (int g_prime = 0; g_prime < n_groups; g_prime++) {
    // phi^{g'}_00 at every H1 dof is block (g', lm = 0). Copy it onto element
    // nodes so each element can apply its own material's cross sections.
    element_restriction.Mult(flux_moments.GetBlock(g_prime * n_flux_moments),
                             phi00_e);
    for (int e = 0; e < n_elements; e++) {
      const Material& material = material_bank.GetByID(element_materials[e]);
      const double production_coeff = GetNuSigmaF(g_prime, material);
      for (int j = 0; j < nodes_per_element; j++) {
        const int i = e * nodes_per_element + j;
        fission_production[i] += production_coeff * phi00_e[i] * front_coeff;
      }
    }
  }
}

void ConstructFissionSource(const mfem::Vector& fission_production,
                            const int group, const double k_eff,
                            const mfem::Array<int>& element_materials,
                            const MaterialBank& material_bank,
                            mfem::Vector& fission_source) {
  const int n_elements = element_materials.Size();
  const int nodes_per_element = fission_source.Size() / n_elements;

  fission_source = 0.0;

  for (int e = 0; e < n_elements; e++) {
    const Material& material = material_bank.GetByID(element_materials[e]);
    const double coeff = GetChi(group, material) / k_eff;
    for (int j = 0; j < nodes_per_element; j++) {
      const int i = e * nodes_per_element + j;
      fission_source[i] += coeff * fission_production[i];
    }
  }
}

void ConstructIndependentSource(const int n_groups,
                                const mfem::Array<int>& element_ind_sources,
                                const std::vector<Source>& ind_sources,
                                mfem::BlockVector& ind_source_vector) {
  const auto n_elements = element_ind_sources.Size();
  const auto nodes_per_element =
      ind_source_vector.GetBlock(0).Size() / n_elements;

  for (auto g = 0; g < n_groups; g++) {
    auto& group_sources = ind_source_vector.GetBlock(g);
    group_sources = 0.0;
    for (auto e = 0; e < n_elements; e++) {
      const auto id = element_ind_sources[e];
      if (id < 0) continue;
      const Source& source = ind_sources[id];
      NEKRT_ASSERT(source.type == SourceType::Volumetric,
                   "Only isotropic volumetric sources are supported in "
                   "ConstructIndependentSource.");
      for (auto i = 0; i < nodes_per_element; i++) {
        const auto j = e * nodes_per_element + i;
        group_sources[j] = source.strengths[g] * kOneOnFourPi;
      }
    }
  }
}

void UpdateFluxMoments(mfem::BlockVector& flux_moments, const int n,
                       const int group, const RealSphericalHarmonics& rsh,
                       const QuadSet2D& spherical_quad_set,
                       const mfem::Vector& angular_flux, const int degree) {
  const int n_moments = (degree + 1) * (degree + 1);
  const auto quad_weight = spherical_quad_set.weights[n];

  for (auto l = 0; l <= degree; l++) {
    for (auto m = -l; m <= l; m++) {
      const int lm = static_cast<int>(RSHFlatIndex(l, m));
      flux_moments.GetBlock(group * n_moments + lm)
          .Add(quad_weight * rsh.GetHarmonic(l, m, n), angular_flux);
    }
  }
}

void UpdateScatterMoments(mfem::BlockVector& scatter_moments, const int n,
                          const int group, const RealSphericalHarmonics& rsh,
                          const QuadSet2D& spherical_quad_set,
                          const mfem::Vector& angular_flux_e, const int degree,
                          const mfem::Array<int>& element_materials,
                          const MaterialBank& material_bank) {
  const int n_groups = static_cast<int>(material_bank.n_groups());
  const int n_moments = (degree + 1) * (degree + 1);
  const int n_elements = element_materials.Size();
  const int nodes_per_element = angular_flux_e.Size() / n_elements;
  const auto quad_weight = spherical_quad_set.weights[n];

  for (auto l = 0; l <= degree; l++) {
    for (auto m = -l; m <= l; m++) {
      const int lm = static_cast<int>(RSHFlatIndex(l, m));
      const double weighted_harmonic = quad_weight * rsh.GetHarmonic(l, m, n);
      for (auto g_prime = 0; g_prime < n_groups; g_prime++) {
        mfem::Vector& moments =
            scatter_moments.GetBlock(g_prime * n_moments + lm);
        for (auto e = 0; e < n_elements; e++) {
          const Material& material =
              material_bank.GetByID(element_materials[e]);
          // Sigma_{s,l} is zero past the material's stored Legendre moments.
          if (l >= material.n_legendre_moments) continue;
          // scattering from the swept group into g'.
          const double coeff =
              weighted_harmonic *
              GetScatterMoment(l, group, g_prime, material, n_groups);
          for (auto j = 0; j < nodes_per_element; j++) {
            const int i = e * nodes_per_element + j;
            moments[i] += coeff * angular_flux_e[i];
          }
        }
      }
    }
  }
}
}  // namespace nekrt
