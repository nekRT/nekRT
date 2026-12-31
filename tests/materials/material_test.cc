// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "materials/material.h"

#include <gtest/gtest.h>

#include <numeric>
#include <vector>

#include "../tests/constants.h"
#include "regions/region.h"
#include "utils/input_parameters.h"

namespace nekrt {
namespace {

// Builds a material whose scatter_moments[i] == i, so every value equals its
// flat index.
Material MakeIndexedMaterial(const int n_moments, const int n_groups) {
  Material material;
  material.n_legendre_moments = n_moments;
  material.scatter_moments.resize(static_cast<size_t>(n_moments) * n_groups *
                                  n_groups);
  std::iota(material.scatter_moments.begin(), material.scatter_moments.end(),
            0.0);
  return material;
}

}  // namespace

TEST(MaterialsMaterial, GetScatterMomentSingleGroup) {
  Material material;
  material.n_legendre_moments = 1;
  material.scatter_moments = {3.5};
  EXPECT_NEAR(GetScatterMoment(0, 0, 0, material, 1), 3.5, kExpNearTolerance);
}

TEST(MaterialsMaterial, GetScatterMomentIndexOrder) {
  constexpr int kGroups = 3;
  const Material material = MakeIndexedMaterial(2, kGroups);
  // The "to" group varies fastest.
  EXPECT_NEAR(GetScatterMoment(0, 0, 0, material, kGroups), 0.0,
              kExpNearTolerance);
  EXPECT_NEAR(GetScatterMoment(0, 0, 2, material, kGroups), 2.0,
              kExpNearTolerance);
  // The "from" group has a stride of n_groups.
  EXPECT_NEAR(GetScatterMoment(0, 1, 0, material, kGroups), 3.0,
              kExpNearTolerance);
  // The moment number has a stride of n_groups^2.
  EXPECT_NEAR(GetScatterMoment(1, 0, 0, material, kGroups), 9.0,
              kExpNearTolerance);
  EXPECT_NEAR(GetScatterMoment(1, 2, 1, material, kGroups), 16.0,
              kExpNearTolerance);
}

TEST(MaterialsMaterial, GetScatterMomentAllEntries) {
  constexpr int kGroups = 3;
  constexpr int kMoments = 2;
  const Material material = MakeIndexedMaterial(kMoments, kGroups);
  for (int m = 0; m < kMoments; ++m) {
    for (int from = 0; from < kGroups; ++from) {
      for (int to = 0; to < kGroups; ++to) {
        EXPECT_NEAR(GetScatterMoment(m, from, to, material, kGroups),
                    m * kGroups * kGroups + from * kGroups + to,
                    kExpNearTolerance)
            << "m=" << m << " from=" << from << " to=" << to;
      }
    }
  }
}

TEST(MaterialsMaterial, GetScatterMomentDistinguishesFromAndTo) {
  Material material;
  material.n_legendre_moments = 1;
  material.scatter_moments = {0.1, 0.2, 0.3, 0.4};
  EXPECT_NEAR(GetScatterMoment(0, 0, 1, material, 2), 0.2, kExpNearTolerance);
  EXPECT_NEAR(GetScatterMoment(0, 1, 0, material, 2), 0.3, kExpNearTolerance);
}

// A material given without nu, fission_xs or chi (a moderator or reflector)
// does not fission, so it must contribute zero to the fission source.
TEST(MaterialsMaterial, NonFissileMaterialHasZeroNuSigmaFAndChi) {
  Material material;
  material.total_xs = {1.0, 2.0};
  EXPECT_EQ(GetNuSigmaF(0, material), 0.0);
  EXPECT_EQ(GetNuSigmaF(1, material), 0.0);
  EXPECT_EQ(GetChi(0, material), 0.0);
  EXPECT_EQ(GetChi(1, material), 0.0);
}

TEST(MaterialsMaterial, FissileMaterialMultipliesNuBySigmaF) {
  Material material;
  material.nu = {2.5, 2.4};
  material.fission_xs = {0.1, 0.3};
  material.chis = {0.0, 1.0};
  EXPECT_NEAR(GetNuSigmaF(0, material), 0.25, kExpNearTolerance);
  EXPECT_NEAR(GetNuSigmaF(1, material), 0.72, kExpNearTolerance);
  EXPECT_EQ(GetChi(0, material), 0.0);
  EXPECT_EQ(GetChi(1, material), 1.0);
}

// IsFissile decides whether the solver needs outer (fission source)
// iterations, so a material that cannot fission must never report true.
TEST(MaterialsMaterial, IsFissileIsFalseWithoutFissionData) {
  Material material;
  material.total_xs = {1.0, 2.0};
  EXPECT_FALSE(IsFissile(material));
}

// Zero fission cross sections, as given for the non-fissile square debugging
// case, mean no fission even though nu and chi are set.
TEST(MaterialsMaterial, IsFissileIsFalseWhenNuSigmaFIsZeroInEveryGroup) {
  Material material;
  material.total_xs = {1.0, 2.0};
  material.nu = {2.5, 2.4};
  material.fission_xs = {0.0, 0.0};
  material.chis = {1.0, 0.0};
  EXPECT_FALSE(IsFissile(material));
}

// Fission in the last group only: every group must be checked, not just the
// first.
TEST(MaterialsMaterial, IsFissileIsTrueWhenOnlyOneGroupFissions) {
  Material material;
  material.total_xs = {1.0, 2.0};
  material.nu = {2.5, 2.4};
  material.fission_xs = {0.0, 0.1};
  material.chis = {1.0, 0.0};
  EXPECT_TRUE(IsFissile(material));
}

TEST(CreateElementMaterialsTest, MapsEachElementToItsRegionsMaterial) {
  // Region and material ids are crossed so that mixing them up shows up.
  const std::vector<Region> regions = {{/*material_id=*/2, /*source_id=*/-1},
                                       {/*material_id=*/0, /*source_id=*/1},
                                       {/*material_id=*/1, /*source_id=*/0}};
  const mfem::Array<int> element_regions({1, 0, 2, 1});

  const mfem::Array<int> element_materials =
      CreateElementMaterials(element_regions, regions);

  ASSERT_EQ(element_materials.Size(), 4);
  EXPECT_EQ(element_materials[0], 0);
  EXPECT_EQ(element_materials[1], 2);
  EXPECT_EQ(element_materials[2], 1);
  EXPECT_EQ(element_materials[3], 0);
}

}  // namespace nekrt
