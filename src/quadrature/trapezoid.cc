// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "quadrature/trapezoid.h"

#include "utils/errors.h"

namespace nekrt {
QuadSet1D Trapezoid(const int n_points, const double a, const double b,
                    const bool is_periodic) {
  QuadSet1D quad_set;
  TrapezoidNodesAndWeights(quad_set, n_points, a, b, is_periodic);
  quad_set.n_nodes = quad_set.weights.Size();
  return quad_set;
}

void TrapezoidNodesAndWeights(QuadSet1D& quad_set, const int n_points,
                              const double a, const double b,
                              const bool is_periodic) {
  NEKRT_ASSERT(n_points >= 2,
               "Number of points passed to TrapezoidNodesAndWeights must "
               "be at least 2.");
  NEKRT_ASSERT(b > a,
               "Upper bound b passed to TrapezoidNodesAndWeights must be "
               "greater than lower bound a.");
  const double delta = !is_periodic
                           ? (b - a) / static_cast<double>(n_points - 1)
                           : (b - a) / static_cast<double>(n_points);
  quad_set.nodes.SetSize(n_points);
  quad_set.weights.SetSize(n_points);
  quad_set.weights = delta;
  for (auto k = 0; k < n_points; k++)
    quad_set.nodes[k] = a + delta * static_cast<double>(k);

  if (!is_periodic) {
    quad_set.weights[0] /= 2.0;
    quad_set.weights[n_points - 1] /= 2.0;
  }
}

}  // namespace nekrt
