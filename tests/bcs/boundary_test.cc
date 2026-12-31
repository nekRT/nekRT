// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "bcs/boundary.h"

#include <gtest/gtest.h>

#include <mfem.hpp>
#include <string>
#include <unordered_map>
#include <vector>

#include "utils/enums.h"
#include "utils/errors.h"
#include "utils/input_parameters.h"

namespace nekrt {
namespace {

// The edge cases of the attribute lookup are tested on AttributeToIndex() in
// tests/mesh/attributes_test.cc.

// Two-element mesh with six boundary elements. The first three boundary
// elements have attribute 1 and the rest have attribute 2, like a GMSH mesh
// with two physical curves.
mfem::Mesh TwoAttributeMesh() {
  mfem::Mesh mesh =
      mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL);
  for (int b = 0; b < mesh.GetNBE(); b++) {
    mesh.SetBdrAttribute(b, b < 3 ? 1 : 2);
  }
  mesh.SetAttributes();
  return mesh;
}

void AddGroup(mfem::Mesh& mesh, const std::string& name, int attribute) {
  mesh.bdr_attribute_sets.CreateAttributeSet(name);
  mesh.bdr_attribute_sets.AddToAttributeSet(name, attribute);
}

TEST(BuildBoundariesTest, KeepsOrderAndType) {
  const std::vector<BoundaryParams> params = {
      {"outer_wall", BoundaryType::Vacuum},
      {"reflective_wall", BoundaryType::Reflective}};

  const std::vector<Boundary> boundaries = BuildBoundaries(params);

  ASSERT_EQ(boundaries.size(), 2);
  EXPECT_EQ(boundaries[0].type, BoundaryType::Vacuum);
  EXPECT_EQ(boundaries[1].type, BoundaryType::Reflective);
}

TEST(CreateElementBoundariesTest, MapsEachBoundaryElement) {
  mfem::Mesh mesh = TwoAttributeMesh();
  AddGroup(mesh, "boundary:outer_wall", 1);
  AddGroup(mesh, "boundary:reflective_wall", 2);
  const std::unordered_map<std::string, int> boundary_ids = {
      {"outer_wall", 0}, {"reflective_wall", 1}};

  const mfem::Array<int> element_boundaries =
      CreateElementBoundaries(boundary_ids, mesh);

  ASSERT_EQ(element_boundaries.Size(), mesh.GetNBE());
  for (int b = 0; b < mesh.GetNBE(); b++) {
    EXPECT_EQ(element_boundaries[b], b < 3 ? 0 : 1) << "boundary element " << b;
  }
}

// Boundary attributes are looked up in the boundary attribute sets, not the
// element ones.
TEST(CreateElementBoundariesTest, IgnoresElementAttributeSets) {
  mfem::Mesh mesh = TwoAttributeMesh();
  mesh.attribute_sets.CreateAttributeSet("boundary:outer_wall");
  mesh.attribute_sets.AddToAttributeSet("boundary:outer_wall", 1);
  const std::unordered_map<std::string, int> boundary_ids = {{"outer_wall", 0}};

  EXPECT_THROW(CreateElementBoundaries(boundary_ids, mesh), Error);
}

TEST(CreateElementBoundariesTest, UnlistedAttributeThrows) {
  mfem::Mesh mesh = TwoAttributeMesh();
  AddGroup(mesh, "boundary:outer_wall", 1);
  AddGroup(mesh, "boundary:reflective_wall", 2);
  // Only one of the two physical groups is listed in the input.
  const std::unordered_map<std::string, int> boundary_ids = {{"outer_wall", 0}};

  EXPECT_THROW(CreateElementBoundaries(boundary_ids, mesh), Error);
}

// Boundary 0 is vacuum and boundary 1 is reflective. In TwoAttributeMesh(),
// attribute 1 is boundary 0 and attribute 2 is boundary 1.
TEST(CreateBoundaryMarkerTest, MarksOnlyAttributesOfTheGivenType) {
  const mfem::Mesh mesh = TwoAttributeMesh();
  const mfem::Array<int> element_boundaries({0, 0, 0, 1, 1, 1});
  const std::vector<Boundary> boundaries = {{BoundaryType::Vacuum},
                                            {BoundaryType::Reflective}};

  const mfem::Array<int> vacuum = CreateBoundaryMarker(
      mesh, element_boundaries, boundaries, BoundaryType::Vacuum);
  const mfem::Array<int> reflective = CreateBoundaryMarker(
      mesh, element_boundaries, boundaries, BoundaryType::Reflective);

  ASSERT_EQ(vacuum.Size(), 2);
  EXPECT_EQ(vacuum[0], 1);
  EXPECT_EQ(vacuum[1], 0);
  ASSERT_EQ(reflective.Size(), 2);
  EXPECT_EQ(reflective[0], 0);
  EXPECT_EQ(reflective[1], 1);
}

// MFEM markers are indexed by attribute - 1 and sized by the largest
// attribute, so attribute numbers that skip values (as GMSH physical tags do)
// leave unmarked gaps.
TEST(CreateBoundaryMarkerTest, IndexesByAttributeWithGaps) {
  mfem::Mesh mesh =
      mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL);
  for (int b = 0; b < mesh.GetNBE(); b++) {
    mesh.SetBdrAttribute(b, b < 3 ? 2 : 5);
  }
  mesh.SetAttributes();
  const mfem::Array<int> element_boundaries({1, 1, 1, 0, 0, 0});
  const std::vector<Boundary> boundaries = {{BoundaryType::Vacuum},
                                            {BoundaryType::Reflective}};

  const mfem::Array<int> vacuum = CreateBoundaryMarker(
      mesh, element_boundaries, boundaries, BoundaryType::Vacuum);

  ASSERT_EQ(vacuum.Size(), 5);
  for (int i = 0; i < vacuum.Size(); i++) {
    EXPECT_EQ(vacuum[i], i == 4 ? 1 : 0) << "attribute " << i + 1;
  }
}

// One boundary condition can cover several physical groups, i.e. attributes.
TEST(CreateBoundaryMarkerTest, MarksEveryAttributeOfAMatchingBoundary) {
  const mfem::Mesh mesh = TwoAttributeMesh();
  const mfem::Array<int> element_boundaries({0, 0, 0, 0, 0, 0});
  const std::vector<Boundary> boundaries = {{BoundaryType::Vacuum}};

  const mfem::Array<int> vacuum = CreateBoundaryMarker(
      mesh, element_boundaries, boundaries, BoundaryType::Vacuum);

  ASSERT_EQ(vacuum.Size(), 2);
  EXPECT_EQ(vacuum[0], 1);
  EXPECT_EQ(vacuum[1], 1);
}

}  // namespace
}  // namespace nekrt
