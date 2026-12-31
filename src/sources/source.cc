// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "sources/source.h"

#include <general/array.hpp>
#include <vector>

#include "utils/input_parameters.h"

namespace nekrt {

std::vector<Source> BuildSources(
    const std::vector<SourceParams>& source_params) {
  std::vector<Source> sources;
  sources.reserve(source_params.size());
  for (const SourceParams& params : source_params) {
    sources.push_back({.type = params.type, .strengths = params.strengths});
  }
  return sources;
}

mfem::Array<int> CreateElementSources(const mfem::Array<int>& element_regions,
                                      const std::vector<Region>& regions) {
  mfem::Array<int> element_sources(element_regions.Size());
  element_sources = -1;
  for (auto i = 0; i < element_regions.Size(); i++) {
    auto region_id = element_regions[i];
    element_sources[i] = regions[region_id].source_id;
  }
  return element_sources;
}

}  // namespace nekrt
