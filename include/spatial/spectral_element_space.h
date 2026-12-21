// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_SPATIAL_SPECTRAL_ELEMENT_SPACE_H_
#define NEKRT_SPATIAL_SPECTRAL_ELEMENT_SPACE_H_

#include <mfem.hpp>

#include "utils/input_parameters.h"

namespace nekrt {
/**
 * @brief Spectral element discretization of a mesh: a continuous H1 space, an
 * element-local L2 twin, and the Gauss-Lobatto-Legendre (GLL) quadrature rules
 * collocated with their nodes.
 *
 * Both spaces use the GLL Lagrange basis of the same order, so they share
 * nodes. The H1 space holds continuous fields such as the angular flux and its
 * moments. The L2 space gives every element its own copy of its nodes, so it
 * can hold fields that jump at material interfaces, such as the scattering and
 * fission sources. L2 dof `e * nodes_per_element + j` is node `j` of element
 * `e`, with nodes in lexicographic order.
 *
 * The node placement in SpatialParams is not used: nodes are always GLL.
 *
 * @note The spaces keep a pointer to the mesh, so the mesh must outlive this
 * object.
 */
class SpectralElementSpace {
 public:
  /**
   * @brief Construct the H1 and L2 spaces and the GLL rules on a mesh.
   *
   * @param mesh Mesh to discretize. It must outlive this object.
   * @param spatial_params Spatial parameters. Only `order` is used.
   */
  SpectralElementSpace(mfem::Mesh& mesh, const SpatialParams& spatial_params);

  /**
   * @brief Polynomial order p of the elements.
   *
   * @return int
   */
  int order() const { return order_; }

  /**
   * @brief Continuous (H1) space with GLL nodes. The streaming-collision
   * operator is assembled and solved on this space.
   *
   * @return mfem::FiniteElementSpace&
   */
  mfem::FiniteElementSpace& h1_space() { return h1_space_; }

  /**
   * @brief Element-local (L2) twin of h1_space(): the same GLL nodes, with
   * interface nodes duplicated in each element that shares them.
   *
   * @return mfem::FiniteElementSpace&
   */
  mfem::FiniteElementSpace& l2_space() { return l2_space_; }

  /**
   * @brief GLL rule for element volume integrals. It is exact for polynomials
   * of degree 2p - 1 and its points are the element's p + 1 GLL nodes per
   * direction, so the mass matrix it assembles is diagonal.
   *
   * @return const mfem::IntegrationRule&
   */
  const mfem::IntegrationRule& volume_rule() const { return *volume_rule_; }

  /**
   * @brief GLL rule for face integrals, collocated with the face nodes. It is
   * exact for polynomials of degree 2p - 1.
   *
   * @return const mfem::IntegrationRule&
   */
  const mfem::IntegrationRule& face_rule() const { return *face_rule_; }

  /**
   * @brief Operator that copies an H1 vector onto element nodes in
   * lexicographic order.
   *
   * Its output is laid out like an l2_space() vector, so `Mult(h1, l2)` turns
   * a continuous field into element-local data with no interpolation. The
   * operator is owned and cached by h1_space(); do not delete it.
   *
   * @return const mfem::ElementRestrictionOperator* Never null.
   */
  const mfem::ElementRestrictionOperator* element_restriction() const {
    return h1_space_.GetElementRestriction(
        mfem::ElementDofOrdering::LEXICOGRAPHIC);
  }

 private:
  // Members are initialized in declaration order: the collections must come
  // before the spaces built on them, and gll_rules_ before the rules.

  /// @brief Polynomial order p of the elements
  const int order_;

  /// @brief GLL quadrature rules that volume_rule_ and face_rule_ point into
  mfem::IntegrationRules gll_rules_;

  /// @brief GLL Lagrange basis for the H1 space
  const mfem::H1_FECollection h1_collection_;

  /// @brief Continuous space
  mfem::FiniteElementSpace h1_space_;

  /// @brief GLL Lagrange basis for the L2 twin
  const mfem::L2_FECollection l2_collection_;

  /// @brief Element-local twin of h1_space_
  mfem::FiniteElementSpace l2_space_;

  /// @brief Volume rule, owned by gll_rules_
  const mfem::IntegrationRule* volume_rule_;

  /// @brief Face rule, owned by gll_rules_
  const mfem::IntegrationRule* face_rule_;
};

}  // namespace nekrt

#endif  // NEKRT_SPATIAL_SPECTRAL_ELEMENT_SPACE_H_
