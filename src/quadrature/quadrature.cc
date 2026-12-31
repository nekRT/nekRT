// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "quadrature/quadrature.h"

#include <numbers>

#include "math/numerics.h"
#include "quadrature/gauss_legendre.h"
#include "quadrature/gauss_lobatto_legendre.h"
#include "quadrature/trapezoid.h"
#include "utils/errors.h"
#include "utils/input_parameters.h"

namespace nekrt {
QuadSet1D Create1DQuadSet(const QuadSetParams& quad_set_params) {
  switch (quad_set_params.type) {
    case QuadSetType::Trapezoid:
      return Trapezoid(static_cast<int>(quad_set_params.n_points),
                       quad_set_params.min, quad_set_params.max,
                       quad_set_params.is_periodic);
    case QuadSetType::GaussLegendre:
      NekRTError(!(DoubleEqual(quad_set_params.min, -1.0) &&
                   DoubleEqual(quad_set_params.max, 1.0)),
                 "GaussLegendre quadrature set can only be created on the "
                 "unit interval");
      return GaussLegendre(static_cast<int>(quad_set_params.n_points));
    case QuadSetType::GaussLobattoLegendre:
      NekRTError(!(DoubleEqual(quad_set_params.min, -1.0) &&
                   DoubleEqual(quad_set_params.max, 1.0)),
                 "GaussLobattoLegendre quadrature set can only be created "
                 "on the unit interval");
      return GaussLobattoLegendre(static_cast<int>(quad_set_params.n_points));
    default:
      NekRTError("QuadSetType passed to Create1DQuadSet not supported.");
  }
}

QuadSet2D Create2DQuadSet(const QuadSet1D& first_axis,
                          const QuadSet1D& second_axis) {
  QuadSet2D quad_set;
  quad_set.weights.SetSize(first_axis.weights.Size() *
                           second_axis.weights.Size());
  for (auto j = 0; j < second_axis.weights.Size(); j++) {
    for (auto i = 0; i < first_axis.weights.Size(); i++) {
      quad_set.weights[j * first_axis.weights.Size() + i] =
          first_axis.weights[i] * second_axis.weights[j];
    }
  }
  quad_set.first_axis_nodes = first_axis.nodes;
  quad_set.second_axis_nodes = second_axis.nodes;
  quad_set.n_nodes = quad_set.weights.Size();

  return quad_set;
}

QuadSet2D SphericalQuadSet(const AngularParams& angular_params) {
  switch (angular_params.quad_type) {
    case SphericalQuadType::TensorProduct: {
      NekRTError(!(DoubleEqual(angular_params.polar_quad_set.min, -1.0) &&
                   DoubleEqual(angular_params.polar_quad_set.max, 1.0)),
                 "The polar quadrature set of a spherical quadrature must "
                 "be on [-1, 1].");
      NekRTError(
          !(DoubleEqual(angular_params.azimuthal_quad_set.min, 0.0) &&
            DoubleEqual(angular_params.azimuthal_quad_set.max,
                        2.0 * std::numbers::pi)),
          "The azimuthal quadrature set of a spherical quadrature must be on "
          "[0, 2 pi].");
      auto azim_quad_set = Create1DQuadSet(angular_params.azimuthal_quad_set);
      auto polar_quad_set = Create1DQuadSet(angular_params.polar_quad_set);
      return Create2DQuadSet(azim_quad_set, polar_quad_set);
    }

    default:
      NekRTError("Angular parameters quadrature type not supported.");
  }
}

double Integrate(const mfem::Vector& grid_function,
                 const mfem::Vector& weights) {
  NEKRT_ASSERT(grid_function.Size() == weights.Size(),
               "Sizes of grid_function and weights passed to Integrate "
               "are not the same.");
  return InnerProduct(grid_function, weights);
}

mfem::Vector PolarToRectangular(const double azimuth, const double polar) {
  mfem::Vector rect(3);
  rect[0] = std::sin(polar) * std::cos(azimuth);
  rect[1] = std::sin(polar) * std::sin(azimuth);
  rect[2] = std::cos(polar);
  return rect;
}
}  // namespace nekrt
