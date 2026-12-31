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

// A continuous (H1) space shares the dofs on element interfaces, so a Cartesian
// mesh has n * p + 1 dofs along an axis with n elements.
TEST_P(SpectralElementSpaceTest, HasContinuousDofCount) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  const int p = order_;
  // 3 x 2 elements in 2D, 2 x 2 x 1 in 3D.
  const int expected = dim_ == 2 ? (3 * p + 1) * (2 * p + 1)
                                 : (2 * p + 1) * (2 * p + 1) * (p + 1);
  EXPECT_EQ(space.h1_space().GetVSize(), expected);
}

// Collocation: the GLL volume rule has one point per element node, and the
// face rule one point per face node.
TEST_P(SpectralElementSpaceTest, RulesAreCollocatedWithTheNodes) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  EXPECT_EQ(space.volume_rule().GetNPoints(),
            space.h1_space().GetFE(0)->GetDof());
  EXPECT_EQ(space.face_rule().GetNPoints(), IntPow(order_ + 1, dim_ - 1));
}

// The volume rule points are the element's nodes, so a nodal source can be
// applied by pointwise multiplication with the diagonal mass.
TEST_P(SpectralElementSpaceTest, VolumeRulePointsAreTheNodes) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  const mfem::IntegrationRule& nodes = space.h1_space().GetFE(0)->GetNodes();
  const mfem::IntegrationRule& rule = space.volume_rule();
  ASSERT_EQ(nodes.GetNPoints(), rule.GetNPoints());

  // The two rules may order points differently, so match each node to a point.
  // MFEM leaves z uninitialized on 2D points, so it is only compared in 3D.
  for (int i = 0; i < nodes.GetNPoints(); i++) {
    const mfem::IntegrationPoint& node = nodes.IntPoint(i);
    bool found = false;
    for (int q = 0; q < rule.GetNPoints() && !found; q++) {
      const mfem::IntegrationPoint& point = rule.IntPoint(q);
      found = std::abs(node.x - point.x) < 1e-12 &&
              std::abs(node.y - point.y) < 1e-12 &&
              (dim_ == 2 || std::abs(node.z - point.z) < 1e-12);
    }
    EXPECT_TRUE(found) << "node " << i << " is not a volume rule point";
  }
}

// The L2 twin holds element-local copies of the same GLL nodes, so interface
// nodes are duplicated: (p + 1)^dim dofs in every element.
TEST_P(SpectralElementSpaceTest, L2TwinHasElementLocalDofCount) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  EXPECT_EQ(space.l2_space().GetVSize(),
            mesh_.GetNE() * IntPow(order_ + 1, dim_));
  EXPECT_EQ(space.l2_space().GetFE(0)->GetOrder(), order_);
}

TEST_P(SpectralElementSpaceTest, ElementRestrictionMapsH1ToL2Twin) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  const mfem::Operator& restriction = *space.element_restriction();
  EXPECT_EQ(restriction.Width(), space.h1_space().GetVSize());
  EXPECT_EQ(restriction.Height(), space.l2_space().GetVSize());
}

// Restricting an H1 field to element nodes gives exactly the L2-twin dofs of
// the same field: same nodes, same ordering, no interpolation. The function is
// asymmetric in x, y and z so that a node-ordering mismatch shows up, and is of
// degree 1 in each coordinate so both spaces represent it exactly.
TEST_P(SpectralElementSpaceTest, ElementRestrictionMatchesL2Interpolation) {
  SpectralElementSpace space(mesh_, MakeSpatialParams(order_));
  mfem::FunctionCoefficient f([](const mfem::Vector& r) {
    const double x = r(0);
    const double y = r(1);
    const double z = r.Size() > 2 ? r(2) : 0.0;
    return 1.0 + x + 2.0 * y + 3.0 * x * y + 5.0 * z + 7.0 * x * z +
           11.0 * y * z;
  });

  mfem::GridFunction h1(&space.h1_space());
  h1.ProjectCoefficient(f);
  mfem::GridFunction l2(&space.l2_space());
  l2.ProjectCoefficient(f);

  mfem::Vector restricted(space.l2_space().GetVSize());
  space.element_restriction()->Mult(h1, restricted);

  for (int i = 0; i < l2.Size(); i++) {
    EXPECT_NEAR(restricted[i], l2[i], 1e-12) << "L2 dof " << i;
  }
}

}  // namespace
}  // namespace nekrt
