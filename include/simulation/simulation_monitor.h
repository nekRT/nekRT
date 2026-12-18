// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_SIMULATION_SIMULATION_MONITOR_H_
#define NEKRT_SIMULATION_SIMULATION_MONITOR_H_

#include <limits>

namespace nekrt {

/**
 * @brief Monitor for simulation progress.
 *
 */
struct SimulationMonitor {
  /// Running k-effective value
  double k_eff = 1.0;

  /// Norm of scattering source
  double scatter_source_norm = std::numeric_limits<double>::infinity();

  /// Norm of fission source
  double fission_source_norm = std::numeric_limits<double>::infinity();

  /// Fission source relative error -- will track either the fission source
  /// directly or k-effective
  double fission_source_error = std::numeric_limits<double>::infinity();

  /// Scatter source relative error
  double scatter_source_error = std::numeric_limits<double>::infinity();
};

/**
 * @brief Update the fission source error and current norm.
 *
 * @param new_fission_source_norm
 * @param simulation_monitor
 */
void UpdateFissionSourceMonitor(const double new_fission_source_norm,
                                SimulationMonitor& simulation_monitor);

/**
 * @brief Update the scatter source error and norm.
 *
 * @param new_scatter_source_norm
 * @param simulation_monitor
 */
void UpdateScatterSourceMonitor(const double new_scatter_source_norm,
                                SimulationMonitor& simulation_monitor);
}  // namespace nekrt

#endif  // NEKRT_SIMULATION_SIMULATION_MONITOR_H_
