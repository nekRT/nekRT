// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "sources/source.h"

#include <gtest/gtest.h>

#include <mfem.hpp>
#include <vector>

#include "regions/region.h"
#include "utils/enums.h"
#include "utils/input_parameters.h"

namespace nekrt {
namespace {

TEST(BuildSourcesTest, KeepsOrderTypeAndStrengths) {
  const std::vector<SourceParams> params = {
      {"core", SourceType::Volumetric, {0.25, 0.0}},
      {"edge", SourceType::Volumetric, {1.0, 2.0}}};

  const std::vector<Source> sources = BuildSources(params);

  ASSERT_EQ(sources.size(), 2);
  EXPECT_EQ(sources[0].type, SourceType::Volumetric);
  EXPECT_EQ(sources[0].strengths, (std::vector<double>{0.25, 0.0}));
  EXPECT_EQ(sources[1].strengths, (std::vector<double>{1.0, 2.0}));
}

TEST(CreateElementSourcesTest, MapsEachElementToItsRegionsSource) {
  // Region 0 is source-free, region 1 uses source 2, region 2 uses source 0.
  const std::vector<Region> regions = {{/*material_id=*/0, /*source_id=*/-1},
                                       {/*material_id=*/0, /*source_id=*/2},
                                       {/*material_id=*/1, /*source_id=*/0}};
  const mfem::Array<int> element_regions({1, 0, 2, 1});

  const mfem::Array<int> element_sources =
      CreateElementSources(element_regions, regions);

  ASSERT_EQ(element_sources.Size(), 4);
  EXPECT_EQ(element_sources[0], 2);
  EXPECT_EQ(element_sources[1], -1);
  EXPECT_EQ(element_sources[2], 0);
  EXPECT_EQ(element_sources[3], 2);
}

}  // namespace
}  // namespace nekrt
