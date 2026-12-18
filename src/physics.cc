// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "physics.h"

#include <linalg/vector.hpp>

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
}  // namespace nekrt
