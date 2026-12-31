// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "materials/material_bank.h"

#include <algorithm>
#include <cstddef>
#include <vector>

#include "utils/errors.h"
#include "utils/input_parameters.h"

namespace nekrt {
namespace {
// The scattering source expansion needs every degree any material supplies, so
// it is the largest Legendre degree over all materials.
int LargestLegendreDegree(const std::vector<Material>& materials) {
  int degree = 0;
  for (const Material& material : materials) {
    degree = std::max(degree, material.n_legendre_moments - 1);
  }
  return degree;
}
}  // namespace

MaterialBank::MaterialBank(const std::vector<MaterialParams>& material_params)
    : materials_(BuildMaterials(material_params)),
      n_groups_(material_params[0].total_xs.size()),
      scatter_source_degree_(LargestLegendreDegree(materials_)) {}

std::vector<Material> MaterialBank::BuildMaterials(
    const std::vector<MaterialParams>& material_params) {
  std::vector<Material> materials;
  materials.reserve(material_params.size());

  for (const MaterialParams& params : material_params) {
    const std::size_t n_groups = params.total_xs.size();
    NEKRT_ASSERT(n_groups > 0, "Material '" + params.name + "' has no groups.");
    Material& material = materials.emplace_back();
    material.total_xs = params.total_xs;
    material.scatter_moments = params.scatter_moments;
    material.nu = params.nu;
    material.fission_xs = params.fission_xs;
    material.chis = params.chis;
    material.n_legendre_moments =
        static_cast<int>(params.scatter_moments.size() / (n_groups * n_groups));
  }
  return materials;
}

}  // namespace nekrt
