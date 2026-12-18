// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "simulation/simulation_monitor.h"

#include "math/numerics.h"

namespace nekrt {

void UpdateFissionSourceMonitor(const double new_fission_source_norm,
                                SimulationMonitor& simulation_monitor) {
  simulation_monitor.fission_source_error = RelativeError(
      new_fission_source_norm, simulation_monitor.fission_source_norm);
  simulation_monitor.fission_source_norm = new_fission_source_norm;
}

void UpdateScatterSourceMonitor(const double new_scatter_source_norm,
                                SimulationMonitor& simulation_monitor) {
  simulation_monitor.scatter_source_error = RelativeError(
      new_scatter_source_norm, simulation_monitor.scatter_source_norm);
  simulation_monitor.scatter_source_norm = new_scatter_source_norm;
}
}  // namespace nekrt
