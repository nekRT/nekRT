// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "physics.h"

#include <cmath>
#include <linalg/blockvector.hpp>
#include <linalg/vector.hpp>

#include "materials/material.h"
#include "math/real_spherical_harmonics.h"
#include "quadrature/quadrature.h"

namespace nekrt {
mfem::Vector ConstructScatterSource(
    const mfem::BlockVector& source_moments,
    const RealSphericalHarmonics& spherical_harmonics, const int group,
    const size_t n) {
  const auto& group_source_moments = source_moments.GetBlock(group);
  const int n_source_vals = group_source_moments.Size();
  mfem::Vector scatter_source(n_source_vals);
  scatter_source = 0.0;
  for (auto i = 0; i < n_source_vals; i++) {
    scatter_source[i] = spherical_harmonics.DirectSphericalHarmonicTransform(
        group_source_moments, n);
  }
  return scatter_source;
}

mfem::Vector ConstructFissionSource(const mfem::BlockVector& flux_moments,
                                    const int group, const double k_eff,
                                    const Material& material) {
  const double chi = material.chis[group];
  const double front_coeff = chi / std::sqrt(4.0 * M_PI) / k_eff;

  const int n_source_vals = flux_moments.GetBlock(0).Size();
  mfem::Vector fission_source(n_source_vals);
  fission_source = 0.0;

  mfem::Vector zeroth_flux_moments;
  for (auto g_prime = 0; g_prime < material.total_xs.size(); g_prime++) {
  }
}

void UpdateFluxMoments(mfem::BlockVector& flux_moments, const int n,
                       const int group, const RealSphericalHarmonics& rsh,
                       const QuadSet2D& spherical_quad_set,
                       const mfem::Vector& angular_flux) {
  const auto quad_weight = spherical_quad_set.weights[n];

  for (auto l = 0; l <= rsh.degree(); l++) {
    for (auto m = -l; m <= rsh.degree(); m++) {
      flux_moments.GetBlock(group).Add(quad_weight * rsh.GetHarmonic(l, m, n),
                                       angular_flux);
    }
  }
}

void UpdateScatterMoments(mfem::BlockVector& scatter_moments, const int n,
                          const int group, const int n_groups,
                          const RealSphericalHarmonics& rsh,
                          const QuadSet2D& spherical_quad_set,
                          const mfem::Vector& angular_flux,
                          const Material& material) {
  const auto quad_weight = spherical_quad_set.weights[n];

  for (auto l = 0; l <= rsh.degree(); l++) {
    for (auto m = -l; m <= rsh.degree(); m++) {
      for (auto g_prime = 0; g_prime < n_groups; g_prime++) {
        scatter_moments.GetBlock(g_prime).Add(
            quad_weight *
                GetScatterMoment(l, g_prime, group, material, n_groups) *
                rsh.GetHarmonic(l, m, n),
            angular_flux);
      }
    }
  }
}
}  // namespace nekrt
