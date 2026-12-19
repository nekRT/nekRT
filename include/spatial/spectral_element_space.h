// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_SPATIAL_SPECTRAL_ELEMENT_SPACE_H_
#define NEKRT_SPATIAL_SPECTRAL_ELEMENT_SPACE_H_

#include <fem/fe_coll.hpp>
#include <fem/fespace.hpp>
#include <fem/restriction.hpp>
#include <linalg/operator.hpp>
#include <mfem.hpp>

#include "utils/input_parameters.h"

namespace nekrt {
class SpectralElementSpace {
 public:
  SpectralElementSpace(mfem::Mesh& mesh, const SpatialParams& spatial_params);

  int order() const { return order_; }
  mfem::FiniteElementSpace& h1_space() const { return h1_space_; }
  mfem::FiniteElementSpace& l2_space() const { return l2_space_; }
  const mfem::IntegrationRule& volume_rule() const { return *volume_rule_; }
  const mfem::IntegrationRule& face_rule() const { return *face_rule_; }
  const mfem::ElementRestrictionOperator* element_restriction() const {
    return *h1_space_.GetElementRestriction(
        mfem::ElementDofOrdering::LEXICOGRAPHIC);
  }

 private:
  const int order_;
  mfem::IntegrationRules gll_rules_;
  const mfem::H1_FECollection h1_collection_;
  mfem::FiniteElementSpace h1_space_;
  const mfem::L2_FECollection l2_collection_;
  mfem::FiniteElementSpace l2_space_;
  const mfem::IntegrationRule* volume_rule_;
  const mfem::IntegrationRule* face_rule_;
};

}  // namespace nekrt

#endif  // NEKRT_SPATIAL_SPECTRAL_ELEMENT_SPACE_H_
