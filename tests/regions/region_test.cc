// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "regions/region.h"

#include <gtest/gtest.h>

#include <mfem.hpp>
#include <string>
#include <unordered_map>
#include <vector>

#include "materials/material_bank.h"
#include "utils/errors.h"
#include "utils/input_parameters.h"

namespace nekrt {
namespace {

// The edge cases of the attribute lookup are tested on AttributeToIndex() in
// tests/mesh/attributes_test.cc.

// Two-element mesh whose elements have attributes 1 and 2, like a GMSH mesh
// with two physical surfaces.
mfem::Mesh TwoElementMesh() {
  mfem::Mesh mesh =
      mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL);
  mesh.SetAttribute(0, 1);
  mesh.SetAttribute(1, 2);
  mesh.SetAttributes();
  return mesh;
}

void AddGroup(mfem::Mesh& mesh, const std::string& name, int attribute) {
  mesh.attribute_sets.CreateAttributeSet(name);
  mesh.attribute_sets.AddToAttributeSet(name, attribute);
}

const std::unordered_map<std::string, int> kMaterialIds = {{"fuel", 0},
                                                           {"water", 1}};
const std::unordered_map<std::string, int> kSourceIds = {{"core", 0}};

TEST(BuildRegionsTest, ResolvesMaterialAndSourceIds) {
  const std::vector<RegionParams> params = {{"fuel_region", "fuel", "core"},
                                            {"water_region", "water", "core"}};

  const std::vector<Region> regions =
      BuildRegions(params, kMaterialIds, kSourceIds);

  ASSERT_EQ(regions.size(), 2);
  EXPECT_EQ(regions[0].material_id, 0);
  EXPECT_EQ(regions[0].source_id, 0);
  EXPECT_EQ(regions[1].material_id, 1);
  EXPECT_EQ(regions[1].source_id, 0);
}

TEST(BuildRegionsTest, OmittedSourceIsMinusOne) {
  const std::vector<RegionParams> params = {{"water_region", "water", ""}};

  const std::vector<Region> regions =
      BuildRegions(params, kMaterialIds, kSourceIds);

  ASSERT_EQ(regions.size(), 1);
  EXPECT_EQ(regions[0].material_id, 1);
  EXPECT_EQ(regions[0].source_id, -1);
}

TEST(BuildRegionsTest, UnknownMaterialThrows) {
  const std::vector<RegionParams> params = {{"r", "steel", ""}};
  EXPECT_THROW(BuildRegions(params, kMaterialIds, kSourceIds), Error);
}

// A misspelled source must not silently give a source-free region.
TEST(BuildRegionsTest, UnknownSourceThrows) {
  const std::vector<RegionParams> params = {{"r", "fuel", "cor"}};
  EXPECT_THROW(BuildRegions(params, kMaterialIds, kSourceIds), Error);
}

TEST(CreateElementRegionsTest, MapsEachElement) {
  mfem::Mesh mesh = TwoElementMesh();
  AddGroup(mesh, "region:fuel", 1);
  AddGroup(mesh, "region:moderator", 2);
  const std::unordered_map<std::string, int> region_ids = {{"fuel", 0},
                                                           {"moderator", 1}};

  const mfem::Array<int> element_regions =
      CreateElementRegions(region_ids, mesh);

  ASSERT_EQ(element_regions.Size(), 2);
  EXPECT_EQ(element_regions[0], 0);
  EXPECT_EQ(element_regions[1], 1);
}

TEST(CreateElementRegionsTest, UnlistedAttributeThrows) {
  mfem::Mesh mesh = TwoElementMesh();
  AddGroup(mesh, "region:fuel", 1);
  AddGroup(mesh, "region:moderator", 2);
  // Only one of the two physical groups is listed in the input.
  const std::unordered_map<std::string, int> region_ids = {{"fuel", 0}};

  EXPECT_THROW(CreateElementRegions(region_ids, mesh), Error);
}

// =======================================================================
// two_squares.msh: the unit squares [0, 1] x [0, 1] (physical surface
// "region:left_region", attribute 9) and [1, 2] x [0, 1]
// ("region:right_region", attribute 10). No attribute equals an element
// number, so a table indexed by element instead of attribute shows up.
// =======================================================================

constexpr int kLeftAttribute = 9;
constexpr int kRightAttribute = 10;
constexpr int kNumGroups = 2;

const std::unordered_map<std::string, int> kTwoSquaresRegionIds = {
    {"left_region", 0}, {"right_region", 1}};

mfem::Mesh TwoSquaresMesh() {
  return mfem::Mesh::LoadFromFile(TEST_DIR "/mesh/two_squares.msh");
}

// Region ids and material ids are crossed (left region -> material 1, right
// region -> material 0) so that mixing them up shows up.
const std::vector<Region> kTwoSquaresRegions = {{1, -1}, {0, -1}};

// Two groups; every material and group has a different total cross section.
MaterialBank TwoGroupMaterials() {
  MaterialParams a;
  a.name = "a";
  a.total_xs = {1.0, 2.0};
  a.scatter_moments = {0.1, 0.2, 0.3, 0.4};
  MaterialParams b;
  b.name = "b";
  b.total_xs = {5.0, 7.0};
  b.scatter_moments = {0.1, 0.2, 0.3, 0.4};
  return MaterialBank({a, b});
}

double CenterX(mfem::Mesh& mesh, const int e) {
  mfem::Vector center;
  mesh.GetElementCenter(e, center);
  return center[0];
}

// The real Gmsh path: physical names -> attribute sets -> regions.
TEST(CreateElementRegionsTest, ReadsGmshPhysicalGroups) {
  mfem::Mesh mesh = TwoSquaresMesh();
  ASSERT_GT(mesh.GetNE(), 0);

  const mfem::Array<int> element_regions =
      CreateElementRegions(kTwoSquaresRegionIds, mesh);

  ASSERT_EQ(element_regions.Size(), mesh.GetNE());
  int n_left = 0;
  for (int e = 0; e < mesh.GetNE(); e++) {
    const bool is_left = CenterX(mesh, e) < 1.0;
    EXPECT_EQ(element_regions[e], is_left ? 0 : 1) << "e=" << e;
    EXPECT_EQ(mesh.GetAttribute(e), is_left ? kLeftAttribute : kRightAttribute)
        << "e=" << e;
    n_left += is_left ? 1 : 0;
  }
  EXPECT_GT(n_left, 0);
  EXPECT_LT(n_left, mesh.GetNE());
}

// The table is indexed by attribute - 1, for PWConstCoefficient. Attributes
// that no element uses hold 0.
TEST(GetTotalXSByAttributeTest, SizedAndIndexedByAttribute) {
  mfem::Mesh mesh = TwoSquaresMesh();
  ASSERT_GT(mesh.GetNE(), 0);
  const MaterialBank material_bank = TwoGroupMaterials();
  const mfem::Array<int> element_regions =
      CreateElementRegions(kTwoSquaresRegionIds, mesh);

  for (int g = 0; g < kNumGroups; g++) {
    const mfem::Vector xs = GetTotalXSByAttribute(
        mesh, element_regions, kTwoSquaresRegions, material_bank, g);
    ASSERT_EQ(xs.Size(), kRightAttribute) << "g=" << g;
    for (int i = 0; i < xs.Size(); i++) {
      double expected = 0.0;
      if (i == kLeftAttribute - 1) {
        expected = material_bank.GetByID(1).total_xs[g];
      } else if (i == kRightAttribute - 1) {
        expected = material_bank.GetByID(0).total_xs[g];
      }
      EXPECT_EQ(xs[i], expected) << "g=" << g << " i=" << i;
    }
  }
}

// Issue #60: the PWConstCoefficient built from the table must give every
// element the total cross section of its own material.
TEST(GetTotalXSByAttributeTest, CoefficientGivesEachElementItsMaterial) {
  mfem::Mesh mesh = TwoSquaresMesh();
  ASSERT_GT(mesh.GetNE(), 0);
  const MaterialBank material_bank = TwoGroupMaterials();
  const mfem::Array<int> element_regions =
      CreateElementRegions(kTwoSquaresRegionIds, mesh);

  for (int g = 0; g < kNumGroups; g++) {
    mfem::PWConstCoefficient total_xs(GetTotalXSByAttribute(
        mesh, element_regions, kTwoSquaresRegions, material_bank, g));
    for (int e = 0; e < mesh.GetNE(); e++) {
      mfem::ElementTransformation* transformation =
          mesh.GetElementTransformation(e);
      const mfem::IntegrationPoint& center =
          mfem::Geometries.GetCenter(mesh.GetElementBaseGeometry(e));
      transformation->SetIntPoint(&center);
      const int material_id = CenterX(mesh, e) < 1.0 ? 1 : 0;
      EXPECT_EQ(total_xs.Eval(*transformation, center),
                material_bank.GetByID(material_id).total_xs[g])
          << "g=" << g << " e=" << e;
    }
  }
}

}  // namespace
}  // namespace nekrt
