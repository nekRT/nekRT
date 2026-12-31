// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "physics.h"

#include <gtest/gtest.h>

#include <cmath>
#include <mfem.hpp>
#include <numbers>
#include <vector>

#include "materials/material.h"
#include "materials/material_bank.h"
#include "math/legendre_polynomials.h"
#include "math/real_spherical_harmonics.h"
#include "quadrature/gauss_legendre.h"
#include "quadrature/quadrature.h"
#include "quadrature/trapezoid.h"
#include "sources/source.h"
#include "spatial/spectral_element_space.h"
#include "utils/enums.h"
#include "utils/input_parameters.h"

// Tests for the functions of Algorithm 1 in the thesis (Section 2.2):
// ConstructScatterSource, ConstructFissionSource, UpdateScatterMoments and
// UpdateFluxMoments.
//
// Moments are stored field-major: block g * n_moments + lm is the spatial field
// of moment lm in group g. Flux moments are H1 fields. Scatter source moments
// and the fission source are element-local (L2) fields, where dof
// e * nodes_per_element + j is node j of element e.

namespace nekrt {
namespace {

constexpr double kTolerance = 1e-13;
constexpr int kNumGroups = 2;

// Element-local fields in the mesh-free tests: two elements of four nodes.
constexpr int kNodesPerElement = 4;
constexpr int kNumElements = 2;
constexpr int kNumElementDofs = kNumElements * kNodesPerElement;

double Sqrt4Pi() { return std::sqrt(4.0 * std::numbers::pi); }

int NumMoments(const int degree) { return (degree + 1) * (degree + 1); }

// Exact for products of harmonics through degree 4 (see the orthonormality
// test in real_spherical_harmonics_test.cc).
QuadSet2D MakeQuadSet() {
  return Create2DQuadSet(Trapezoid(10, 0.0, 2.0 * std::numbers::pi),
                         GaussLegendre(5));
}

mfem::BlockVector MakeMoments(const int n_moments, const int block_size) {
  mfem::Array<int> offsets(kNumGroups * n_moments + 1);
  for (int i = 0; i < offsets.Size(); i++) offsets[i] = i * block_size;
  mfem::BlockVector moments(offsets);
  moments = 0.0;
  return moments;
}

// Expansion coefficients c_lm of a test angular function f = sum c_lm Y_lm.
mfem::Vector ExpansionCoefficients(const int n_moments) {
  mfem::Vector c(n_moments);
  for (int lm = 0; lm < n_moments; lm++) c[lm] = std::sin(lm + 1.0);
  return c;
}

// Two materials with different cross sections in every slot. Material 0 has
// Legendre moments l = 0, 1; material 1 has only l = 0. Scattering is
// asymmetric (0 -> 1 != 1 -> 0) so that from/to mix-ups show up.
std::vector<MaterialParams> MakeMaterialParams() {
  MaterialParams a;
  a.name = "a";
  a.total_xs = {1.0, 2.0};
  a.nu = {2.5, 2.4};
  a.fission_xs = {0.008, 0.125};
  a.chis = {0.9, 0.1};
  // [l][from][to]
  a.scatter_moments = {0.5, 0.1,  0.05, 0.8,   // l = 0
                       0.2, 0.04, 0.01, 0.3};  // l = 1

  MaterialParams b;
  b.name = "b";
  b.total_xs = {1.5, 2.5};
  b.nu = {2.6, 2.45};
  b.fission_xs = {0.02, 0.25};
  b.chis = {0.7, 0.3};
  b.scatter_moments = {0.6, 0.2, 0.03, 0.9};  // l = 0

  return {a, b};
}

// Sigma_{s,l}^{from -> to}, zero for moments the material does not have.
double ScatterXS(const Material& material, const int l, const int from,
                 const int to) {
  if (l >= material.n_legendre_moments) return 0.0;
  return GetScatterMoment(l, from, to, material, kNumGroups);
}

int Degree(const int lm) { return static_cast<int>(std::sqrt(lm + 0.5)); }

// Y_lm(Omega_n) for the flat index lm = l * l + l + m.
double Y(const RealSphericalHarmonics& harmonics, const int lm,
         const size_t n) {
  const int l = Degree(lm);
  return harmonics.GetHarmonic(l, lm - l * l - l, static_cast<int>(n));
}

// ---------------------------------------------------------------------------
// UpdateFluxMoments: phi^g_{lm,new} += w_n psi_n^g Y_lm(Omega_n) (Eq. 2.11)
// ---------------------------------------------------------------------------

constexpr int kFluxDegree = 2;
constexpr int kNumDofs = 3;

TEST(UpdateFluxMoments, IsotropicFluxHasOnlyAZerothMoment) {
  QuadSet2D quad_set = MakeQuadSet();
  RealSphericalHarmonics harmonics(quad_set, kFluxDegree);
  const int n_moments = NumMoments(kFluxDegree);
  mfem::BlockVector phi = MakeMoments(n_moments, kNumDofs);

  const mfem::Vector psi{0.5, 2.0, 7.0};
  for (size_t n = 0; n < quad_set.n_nodes; n++) {
    UpdateFluxMoments(phi, n, 1, harmonics, quad_set, psi, kFluxDegree);
  }

  // phi_00 = integral of psi * Y_00 = psi * sqrt(4 pi)
  for (int i = 0; i < kNumDofs; i++) {
    EXPECT_NEAR(phi.GetBlock(n_moments)[i], psi[i] * Sqrt4Pi(), kTolerance)
        << "dof=" << i;
    for (int lm = 1; lm < n_moments; lm++) {
      EXPECT_NEAR(phi.GetBlock(n_moments + lm)[i], 0.0, kTolerance)
          << "lm=" << lm << " dof=" << i;
    }
  }
  for (int lm = 0; lm < n_moments; lm++) {
    for (int i = 0; i < kNumDofs; i++) {
      EXPECT_EQ(phi.GetBlock(lm)[i], 0.0) << "group 0 lm=" << lm;
    }
  }
}

// Accumulating psi = sum c_lm Y_lm over a quadrature that integrates the
// products exactly recovers c_lm in every dof.
TEST(UpdateFluxMoments, RecoversExpansionCoefficients) {
  QuadSet2D quad_set = MakeQuadSet();
  RealSphericalHarmonics harmonics(quad_set, kFluxDegree);
  const int n_moments = NumMoments(kFluxDegree);
  mfem::BlockVector phi = MakeMoments(n_moments, kNumDofs);
  const mfem::Vector c = ExpansionCoefficients(n_moments);

  mfem::Vector psi(kNumDofs);
  for (size_t n = 0; n < quad_set.n_nodes; n++) {
    const double f = harmonics.DirectSphericalHarmonicTransform(c, n);
    for (int i = 0; i < kNumDofs; i++) psi[i] = (i + 1) * f;
    UpdateFluxMoments(phi, n, 0, harmonics, quad_set, psi, kFluxDegree);
  }

  for (int lm = 0; lm < n_moments; lm++) {
    for (int i = 0; i < kNumDofs; i++) {
      EXPECT_NEAR(phi.GetBlock(lm)[i], (i + 1) * c[lm], kTolerance)
          << "lm=" << lm << " dof=" << i;
      EXPECT_EQ(phi.GetBlock(n_moments + lm)[i], 0.0) << "group 1 lm=" << lm;
    }
  }
}

TEST(UpdateFluxMoments, AddsToExistingMoments) {
  QuadSet2D quad_set = MakeQuadSet();
  RealSphericalHarmonics harmonics(quad_set, kFluxDegree);
  const int n_moments = NumMoments(kFluxDegree);
  mfem::BlockVector phi = MakeMoments(n_moments, kNumDofs);
  phi = 1.0;

  const int n = 3;
  const double weight = quad_set.weights[n];
  const mfem::Vector psi{0.5, 2.0, 7.0};
  UpdateFluxMoments(phi, n, 0, harmonics, quad_set, psi, kFluxDegree);

  for (int lm = 0; lm < n_moments; lm++) {
    for (int i = 0; i < kNumDofs; i++) {
      EXPECT_NEAR(phi.GetBlock(lm)[i],
                  1.0 + weight * Y(harmonics, lm, n) * psi[i], kTolerance)
          << "lm=" << lm << " dof=" << i;
      EXPECT_EQ(phi.GetBlock(n_moments + lm)[i], 1.0) << "group 1 lm=" << lm;
    }
  }
}

// ---------------------------------------------------------------------------
// ConstructScatterSource: q_n^g = sum_{l <= L_q} sum_m q^g_{lm,old} Y_lm
// ---------------------------------------------------------------------------

// The harmonics are built at L = 3 but the source is truncated at L_q = 1, so
// only the first (L_q + 1)^2 moments contribute. Group 0 holds a sentinel that
// must not leak into group 1. q_n is overwritten, not added to.
TEST(ConstructScatterSource, SumsOnlyThatGroupThroughDegreeLq) {
  QuadSet2D quad_set = MakeQuadSet();
  RealSphericalHarmonics harmonics(quad_set, 3);
  const int n_q_moments = NumMoments(1);
  mfem::BlockVector q_old = MakeMoments(n_q_moments, kNumElementDofs);
  const mfem::Vector c = ExpansionCoefficients(n_q_moments);
  for (int lm = 0; lm < n_q_moments; lm++) {
    for (int i = 0; i < kNumElementDofs; i++) {
      q_old.GetBlock(lm)[i] = -5.0;
      q_old.GetBlock(n_q_moments + lm)[i] = (i + 1) * c[lm];
    }
  }

  // Expected value through the existing transform, zero-padded to L = 3.
  mfem::Vector padded(NumMoments(3));
  padded = 0.0;
  for (int lm = 0; lm < n_q_moments; lm++) padded[lm] = c[lm];

  mfem::Vector q_n(kNumElementDofs);
  for (size_t n = 0; n < quad_set.n_nodes; n++) {
    q_n = 99.0;
    ConstructScatterSource(q_n, q_old, harmonics, 1, n, 1);
    const double expected =
        harmonics.DirectSphericalHarmonicTransform(padded, n);
    ASSERT_EQ(q_n.Size(), kNumElementDofs);
    for (int i = 0; i < kNumElementDofs; i++) {
      EXPECT_NEAR(q_n[i], (i + 1) * expected, kTolerance)
          << "n=" << n << " dof=" << i;
    }
  }
}

// ---------------------------------------------------------------------------
// UpdateScatterMoments:
// q^{g'}_{lm,new}[e, j] += w_n Sigma_{s,l,e}^{g -> g'} psi_n^g[e, j] Y_lm
// (Eq. 2.15). Two elements of different materials.
// ---------------------------------------------------------------------------

constexpr int kScatterDegree = 2;

// Element-local angular flux at ordinate n: node j of element e holds
// (e + 1) * (j + 1) * value.
mfem::Vector ElementFlux(const double value) {
  mfem::Vector psi_e(kNumElementDofs);
  for (int e = 0; e < kNumElements; e++) {
    for (int j = 0; j < kNodesPerElement; j++) {
      psi_e[e * kNodesPerElement + j] = (e + 1) * (j + 1) * value;
    }
  }
  return psi_e;
}

// psi^g = sum c_lm Y_lm in group `from` only, accumulated over all ordinates,
// gives q^{g'}_lm[e, j] = Sigma_{s,l,e}^{from -> g'} (e + 1)(j + 1) c_lm in
// every group g'. Sigma_{s,l} is zero past each material's moment count
// (l = 2 in material 0, l >= 1 in material 1).
TEST(UpdateScatterMoments, RecoversMomentsTimesElementCrossSections) {
  QuadSet2D quad_set = MakeQuadSet();
  RealSphericalHarmonics harmonics(quad_set, kScatterDegree);
  const int n_q_moments = NumMoments(kScatterDegree);
  const MaterialBank material_bank(MakeMaterialParams());
  const mfem::Array<int> element_materials{0, 1};
  const mfem::Vector c = ExpansionCoefficients(n_q_moments);

  for (int from = 0; from < kNumGroups; from++) {
    mfem::BlockVector q_new = MakeMoments(n_q_moments, kNumElementDofs);
    for (size_t n = 0; n < quad_set.n_nodes; n++) {
      const mfem::Vector psi_e =
          ElementFlux(harmonics.DirectSphericalHarmonicTransform(c, n));
      UpdateScatterMoments(q_new, n, from, harmonics, quad_set, psi_e,
                           kScatterDegree, element_materials, material_bank);
    }

    for (int to = 0; to < kNumGroups; to++) {
      for (int lm = 0; lm < n_q_moments; lm++) {
        const mfem::Vector& block = q_new.GetBlock(to * n_q_moments + lm);
        for (int e = 0; e < kNumElements; e++) {
          const double xs =
              ScatterXS(material_bank.GetByID(element_materials[e]), Degree(lm),
                        from, to);
          for (int j = 0; j < kNodesPerElement; j++) {
            EXPECT_NEAR(block[e * kNodesPerElement + j],
                        xs * (e + 1) * (j + 1) * c[lm], kTolerance)
                << "from=" << from << " to=" << to << " lm=" << lm << " e=" << e
                << " j=" << j;
          }
        }
      }
    }
  }
}

TEST(UpdateScatterMoments, AddsToExistingMoments) {
  QuadSet2D quad_set = MakeQuadSet();
  RealSphericalHarmonics harmonics(quad_set, kScatterDegree);
  const int n_q_moments = NumMoments(kScatterDegree);
  const MaterialBank material_bank(MakeMaterialParams());
  const mfem::Array<int> element_materials{0, 1};
  mfem::BlockVector q_new = MakeMoments(n_q_moments, kNumElementDofs);
  q_new = 1.0;

  const int n = 3;
  const double weight = quad_set.weights[n];
  const int from = 1;
  const mfem::Vector psi_e = ElementFlux(1.0);
  UpdateScatterMoments(q_new, n, from, harmonics, quad_set, psi_e,
                       kScatterDegree, element_materials, material_bank);

  for (int to = 0; to < kNumGroups; to++) {
    for (int lm = 0; lm < n_q_moments; lm++) {
      const mfem::Vector& block = q_new.GetBlock(to * n_q_moments + lm);
      for (int e = 0; e < kNumElements; e++) {
        const double xs = ScatterXS(material_bank.GetByID(element_materials[e]),
                                    Degree(lm), from, to);
        for (int j = 0; j < kNodesPerElement; j++) {
          const int i = e * kNodesPerElement + j;
          EXPECT_NEAR(block[i],
                      1.0 + weight * xs * psi_e[i] * Y(harmonics, lm, n),
                      kTolerance)
              << "to=" << to << " lm=" << lm << " e=" << e << " j=" << j;
        }
      }
    }
  }
}

// UpdateScatterMoments over all ordinates followed by ConstructScatterSource
// is Eq. 2.7 truncated at L_q, by the addition theorem (Eq. 2.8). This holds
// for any psi, not only band-limited ones, so psi is a smooth non-polynomial
// function of direction.
TEST(UpdateScatterMoments, RoundTripMatchesLegendreScatteringSource) {
  QuadSet2D quad_set = MakeQuadSet();
  const int degree = 2;
  RealSphericalHarmonics harmonics(quad_set, degree);
  const int n_q_moments = NumMoments(degree);
  const MaterialBank material_bank(MakeMaterialParams());
  const mfem::Array<int> element_materials{0, 1};
  const int n_nodes = static_cast<int>(quad_set.n_nodes);

  std::vector<mfem::Vector> omega(n_nodes);
  for (int n = 0; n < n_nodes; n++) {
    const int n_az = quad_set.first_axis_nodes.Size();
    omega[n] =
        PolarToRectangular(quad_set.first_axis_nodes[n % n_az],
                           std::acos(quad_set.second_axis_nodes[n / n_az]));
  }
  auto psi_value = [&](const int group, const int n) {
    return std::exp(0.7 * omega[n](0) - 0.3 * omega[n](1) + 0.5 * omega[n](2)) +
           group;
  };

  mfem::BlockVector q_new = MakeMoments(n_q_moments, kNumElementDofs);
  for (int g = 0; g < kNumGroups; g++) {
    for (int n = 0; n < n_nodes; n++) {
      UpdateScatterMoments(q_new, n, g, harmonics, quad_set,
                           ElementFlux(psi_value(g, n)), degree,
                           element_materials, material_bank);
    }
  }

  mfem::Vector q_n(kNumElementDofs);
  for (int to = 0; to < kNumGroups; to++) {
    for (int n = 0; n < n_nodes; n += 3) {
      ConstructScatterSource(q_n, q_new, harmonics, to, n, degree);
      for (int e = 0; e < kNumElements; e++) {
        const Material& material = material_bank.GetByID(element_materials[e]);
        // Eq. 2.7: sum_g' sum_l sum_n' w_n' (2l+1)/(4 pi) P_l(Omega_n' .
        // Omega_n) Sigma_{s,l}^{g' -> g} psi_n'^g'
        double expected = 0.0;
        for (int from = 0; from < kNumGroups; from++) {
          for (int l = 0; l <= degree; l++) {
            const double xs = ScatterXS(material, l, from, to);
            for (int n_prime = 0; n_prime < n_nodes; n_prime++) {
              expected +=
                  quad_set.weights[n_prime] *
                  LegendreExpansionCoefficient(l, omega[n_prime] * omega[n]) *
                  xs * psi_value(from, n_prime);
            }
          }
        }
        for (int j = 0; j < kNodesPerElement; j++) {
          EXPECT_NEAR(q_n[e * kNodesPerElement + j],
                      (e + 1) * (j + 1) * expected, 1e-12)
              << "to=" << to << " n=" << n << " e=" << e << " j=" << j;
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
// ConstructFissionProduction followed by ConstructFissionSource:
// q^g_fission[e, j] = chi^g_e / (sqrt(4 pi) k) sum_g' nuSigma_f,e^g'
//                     phi^g'_{00,outer}[e, j]
// ---------------------------------------------------------------------------

// A 2 x 1 mesh of order 2, so the two elements (materials 0 and 1) share an
// edge of nodes. phi_00 is a different non-uniform field per group, and the
// higher flux moments hold a sentinel that must be ignored.
TEST(ConstructFissionSource, UsesEachElementsMaterialAndOnlyPhi00) {
  mfem::Mesh mesh =
      mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL);
  SpatialParams params;
  params.order = 2;
  SpectralElementSpace space(mesh, params);
  const mfem::Operator& restriction = *space.element_restriction();
  const int h1_size = space.h1_space().GetVSize();
  const int l2_size = space.l2_space().GetVSize();
  const int nodes_per_element = l2_size / mesh.GetNE();

  const MaterialBank material_bank(MakeMaterialParams());
  const mfem::Array<int> element_materials{0, 1};
  const int n_phi_moments = NumMoments(1);
  const double k_eff = 1.25;

  mfem::BlockVector phi_outer = MakeMoments(n_phi_moments, h1_size);
  phi_outer = 1000.0;
  std::vector<mfem::Vector> phi00_e(kNumGroups, mfem::Vector(l2_size));
  for (int g = 0; g < kNumGroups; g++) {
    mfem::FunctionCoefficient f([g](const mfem::Vector& r) {
      return (g + 1) * (1.0 + r(0) + 2.0 * r(1));
    });
    mfem::GridFunction phi00(&space.h1_space(),
                             phi_outer.GetBlock(g * n_phi_moments).GetData());
    phi00.ProjectCoefficient(f);
    restriction.Mult(phi00, phi00_e[g]);
  }

  mfem::Vector workspace(l2_size);
  mfem::Vector production(l2_size);
  production = 99.0;
  ConstructFissionProduction(phi_outer, restriction, n_phi_moments,
                             element_materials, material_bank, workspace,
                             production);
  mfem::Vector q_fission(l2_size);
  for (int g = 0; g < kNumGroups; g++) {
    q_fission = 99.0;
    ConstructFissionSource(production, g, k_eff, element_materials,
                           material_bank, q_fission);
    ASSERT_EQ(q_fission.Size(), l2_size);
    for (int e = 0; e < mesh.GetNE(); e++) {
      const Material& material = material_bank.GetByID(element_materials[e]);
      for (int j = 0; j < nodes_per_element; j++) {
        const int i = e * nodes_per_element + j;
        double expected = 0.0;
        for (int g_prime = 0; g_prime < kNumGroups; g_prime++) {
          expected += GetNuSigmaF(g_prime, material) * phi00_e[g_prime][i];
        }
        expected *= material.chis[g] / (Sqrt4Pi() * k_eff);
        EXPECT_NEAR(q_fission[i], expected, kTolerance)
            << "g=" << g << " e=" << e << " j=" << j;
      }
    }
  }
}

// Three elements of order 2 (9 nodes each). Element 0 is in a source-free
// region, element 1 uses source 1 and element 2 uses source 0. Strengths are
// totals over all angles (n/cm^3/s), so the isotropic angular source is
// strength / 4 pi, at every node of the element.
TEST(ConstructIndependentSource, FillsEveryNodeOfSourcedElements) {
  mfem::Mesh mesh =
      mfem::Mesh::MakeCartesian2D(3, 1, mfem::Element::QUADRILATERAL);
  SpatialParams params;
  params.order = 2;
  SpectralElementSpace space(mesh, params);
  const int l2_size = space.l2_space().GetVSize();
  const int nodes_per_element = l2_size / mesh.GetNE();

  const std::vector<Source> sources = {{SourceType::Volumetric, {4.0, 0.0}},
                                       {SourceType::Volumetric, {1.0, 8.0}}};
  const mfem::Array<int> element_sources{-1, 1, 0};

  mfem::Array<int> offsets(kNumGroups + 1);
  for (int i = 0; i <= kNumGroups; i++) offsets[i] = i * l2_size;
  mfem::BlockVector q_independent(offsets);
  q_independent = 99.0;

  ConstructIndependentSource(kNumGroups, element_sources, sources,
                             q_independent);

  for (int g = 0; g < kNumGroups; g++) {
    for (int e = 0; e < mesh.GetNE(); e++) {
      const double expected =
          element_sources[e] < 0
              ? 0.0
              : sources[element_sources[e]].strengths[g] / (4.0 * M_PI);
      for (int j = 0; j < nodes_per_element; j++) {
        EXPECT_NEAR(q_independent.GetBlock(g)[e * nodes_per_element + j],
                    expected, kTolerance)
            << "g=" << g << " e=" << e << " j=" << j;
      }
    }
  }
}

}  // namespace
}  // namespace nekrt
