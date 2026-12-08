// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "spatial/spectral_element_space.h"

#include <gtest/gtest.h>

#include <cmath>
#include <mfem.hpp>
#include <tuple>

#include "utils/input_parameters.h"

namespace nekrt {
namespace {

SpatialParams MakeSpatialParams(int order) {
  SpatialParams params;
  params.order = static_cast<std::size_t>(order);
  return params;
}

int IntPow(int base, int exponent) {
  int result = 1;
  for (int i = 0; i < exponent; i++) result *= base;
  return result;
}

// (dimension, order)
class SpectralElementSpaceTest
    : public ::testing::TestWithParam<std::tuple<int, int>> {
 protected:
  void SetUp() override {
    const auto [dim, order] = GetParam();
    dim_ = dim;
    order_ = order;
    mesh_ =
        dim == 2
            ? mfem::Mesh::MakeCartesian2D(3, 2, mfem::Element::QUADRILATERAL)
            : mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::HEXAHEDRON);
  }

  int dim_ = 0;
  int order_ = 0;
  mfem::Mesh mesh_;
};

INSTANTIATE_TEST_SUITE_P(DimensionsAndOrders, SpectralElementSpaceTest,
                         ::testing::Combine(::testing::Values(2, 3),
                                            ::testing::Values(1, 2, 4)));

TEST_P(SpectralElementSpaceTest, StoresOrder) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  EXPECT_EQ(space.order(), order_);
}

// A discontinuous space has (p+1)^dim dofs per element and none shared. A
// continuous (H1) space would have fewer.
TEST_P(SpectralElementSpaceTest, HasDiscontinuousDofCount) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  EXPECT_EQ(space.fe_space().GetVSize(),
            mesh_.GetNE() * IntPow(order_ + 1, dim_));
}

// Every dof belongs to exactly one element, so the material of a dof is the
// material of its element.
TEST_P(SpectralElementSpaceTest, EveryDofBelongsToExactlyOneElement) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  mfem::FiniteElementSpace& fes = space.fe_space();
  mfem::Array<int> owner_count(fes.GetVSize());
  owner_count = 0;
  mfem::Array<int> dofs;
  for (int e = 0; e < mesh_.GetNE(); e++) {
    fes.GetElementDofs(e, dofs);
    for (const int dof : dofs) {
      ASSERT_GE(dof, 0) << "element " << e;
      owner_count[dof]++;
    }
  }
  for (int i = 0; i < owner_count.Size(); i++) {
    EXPECT_EQ(owner_count[i], 1) << "dof " << i;
  }
}

// Collocation: the GLL volume rule has one point per element node, and the
// face rule one point per face node.
TEST_P(SpectralElementSpaceTest, RulesAreCollocatedWithTheNodes) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  EXPECT_EQ(space.volume_rule().GetNPoints(),
            space.fe_space().GetFE(0)->GetDof());
  EXPECT_EQ(space.face_rule().GetNPoints(), IntPow(order_ + 1, dim_ - 1));
}

// The volume rule points are the element's nodes, so a nodal source can be
// applied by pointwise multiplication with the diagonal mass.
TEST_P(SpectralElementSpaceTest, VolumeRulePointsAreTheNodes) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  const mfem::IntegrationRule& nodes = space.fe_space().GetFE(0)->GetNodes();
  const mfem::IntegrationRule& rule = space.volume_rule();
  ASSERT_EQ(nodes.GetNPoints(), rule.GetNPoints());

  // The two rules may order points differently, so match each node to a point.
  for (int i = 0; i < nodes.GetNPoints(); i++) {
    const mfem::IntegrationPoint& node = nodes.IntPoint(i);
    bool found = false;
    for (int q = 0; q < rule.GetNPoints() && !found; q++) {
      const mfem::IntegrationPoint& point = rule.IntPoint(q);
      found = std::abs(node.x - point.x) < 1e-12 &&
              std::abs(node.y - point.y) < 1e-12 &&
              std::abs(node.z - point.z) < 1e-12;
    }
    EXPECT_TRUE(found) << "node " << i << " is not a volume rule point";
  }
}

}  // namespace
}  // namespace nekrt
