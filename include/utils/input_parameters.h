// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_UTILS_INPUT_PARAMETERS_H_
#define NEKRT_UTILS_INPUT_PARAMETERS_H_

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>

#include "quadrature/quad_set_params.h"
#include "quadrature/quadrature.h"
#include "utils/enums.h"

namespace nekrt {

/**
 * @brief `problem` block parameters.
 *
 */
struct ProblemParams {
  /// @brief Name of the problem
  std::string name;

  /// @brief Run mode of simulation
  RunMode run_mode = RunMode::FixedSource;
};

/**
 * @brief `mesh` block parameters.
 *
 */
struct MeshParams {
  /// @brief File name of mesh with relative path
  std::string filename;
};

/**
 * @brief Individual boundaries.
 *
 */
struct BoundaryParams {
  /// @brief Must match the prefix-free boundary group name in the mesh.
  std::string name;

  /// @brief Boundary type
  BoundaryType type = BoundaryType::Vacuum;
};

/**
 * @brief Individual material properties.
 *
 */
struct MaterialParams {
  /// @brief Unique material name (lowercase letters, digits, and underscores).
  std::string name;

  /// @brief Total cross section per group in 1/cm, ordered lowest energy to
  /// highest.
  std::vector<double> total_xs;

  /// @brief Legendre scattering moments in 1/cm, flattened from the YAML
  /// `scatter_xs[moment][from_group][to_group]` in that order (row-major), so
  /// the entry is `scatter_moments[(moment * G + from) * G + to]` with `G` =
  /// `total_xs.size()`. Holds `G * G` entries per listed moment.
  std::vector<double> scatter_moments;

  /// Number of neutrons produced per fission event, ordered lowest energy group
  /// to highest.
  std::vector<double> nu;

  /// Total cross sections per group in 1/cm, values stored as a vector in
  /// *increasing* energy group.
  std::vector<double> sigma_fs;

  /// \f$\xi\f$ fraction of the number of neutrons born into an energy group.
  /// Values are stored as a vector in *increasing* energy group.
  std::vector<double> chis;
};

/**
 * @brief Individual source properties.
 *
 */
struct SourceParams {
  /// @brief Unique source name (lowercase letters, digits, and underscores).
  std::string name;

  /// @brief Kind of source
  SourceType type = SourceType::Volumetric;

  /// @brief Isotropic source strength per group in n/cm^3/s/str
  std::vector<double> strengths;
};

/**
 * @brief Individual regions and the sources and materials they are made of.
 *
 */
struct RegionParams {
  /// @brief Unique region name.
  std::string name;

  /// @brief Material name.
  std::string material_name;

  /// @brief Source name.
  std::string source_name;
};

/**
 * @brief `source_iterations` sub-block parameters.
 *
 */
struct SourceIterParams {
  /// @brief Convergence tolerance for the source iteration.
  double tolerance = 1.0e-8;

  /// Maximum number of source iterations.
  unsigned int max_iterations = 100;

  /// @brief Degree of spherical harmonics to store for the source.
  int spherical_harmonics_degree;
};

/**
 * @brief `angular` block parameters.
 *
 */
struct AngularParams {
  /// @brief Angular treatment model
  AngularModel model = AngularModel::DiscreteOrdinates;

  /// @brief Type of spherical quadrature set
  SphericalQuadType quad_type = SphericalQuadType::TensorProduct;

  /// @brief Polar quadrature set over the polar cosine, [-1, 1]. Only used when
  /// `quad_type` is `TensorProduct`.
  QuadSetParams polar_quad_set;

  /// @brief Azimuthal quadrature set over [0, 2*pi]. Only used when `quad_type`
  /// is `TensorProduct`.
  QuadSetParams azimuthal_quad_set;
};

/**
 * @brief `spatial` block parameters.
 *
 */
struct SpatialParams {
  /// @brief Node placement strategy within spectral elements. This can be based
  /// on any of the available quadrature sets, but we almost always go with the
  /// GaussLobattoLegendre set.
  QuadSetType se_node_placement = QuadSetType::GaussLobattoLegendre;

  /// @brief Polynomial order of the elements (at least 1).
  std::size_t order = 1;
};

/**
 * @brief `solver` block parameters.
 *
 */
struct SolverParams {
  /// @brief Source iteration parameters
  SourceIterParams source_iter_params;

  /// @brief Degree of angular flux moments to use to make an initial for a
  /// GMRES solve.
  int gmres_angular_flux_degree;
};

/**
 * @brief `output` block parameters.
 *
 */
struct OutputParams {
  /// @brief Output format
  OutputFormat output_format = OutputFormat::VTKHDF;

  /// @brief Values to be exported at the end of the simulation
  std::vector<ExportValues> export_values;
};

/**
 * @brief Input parameters for simulation from the user.
 *
 */
struct InputParameters {
  /// @brief Problem parameters
  ProblemParams problem_params;

  /// @brief Mesh parameters
  MeshParams mesh_params;

  /// @brief Set of all materials in simulation
  std::vector<MaterialParams> materials;

  /// @brief Set of all sources in simulation
  std::vector<SourceParams> sources;

  /// @brief Set of all regions in simulation
  std::vector<RegionParams> regions;

  /// @brief Set of all boundaries in simulation
  std::vector<BoundaryParams> boundaries;

  /// @brief Angular discretization parameters
  AngularParams angular_params;

  /// @brief Spatial spectral element parameters
  SpatialParams spatial_params;

  /// @brief Solver parameters
  SolverParams solver_params;

  /// @brief Output parameters
  OutputParams output_params;
};

/**
 * @brief Creates a map from each entry's name to its index in `entries`.
 *
 * The Build*() functions (for example BuildMaterials()) keep the input order,
 * so the index of an entry is also the ID of the object built from it.
 *
 * @tparam T A parameter struct with a `name` member, such as MaterialParams.
 * @param entries Entries with unique names (see CheckInputParameters()).
 * @return Map from entry name to its index in `entries`.
 */
template <typename T>
std::unordered_map<std::string, int> CreateNameIndexMap(
    const std::vector<T>& entries) {
  std::unordered_map<std::string, int> name_to_index;
  name_to_index.reserve(entries.size());
  for (int i = 0; i < static_cast<int>(entries.size()); ++i) {
    name_to_index.emplace(entries[i].name, i);
  }
  return name_to_index;
}

/**
 * @brief Resolves the mesh file name from the input file against the input
 * file's directory.
 *
 * A relative `mesh_filename` is relative to the directory of `input_filename`,
 * not to the working directory. An absolute `mesh_filename` is returned
 * unchanged.
 *
 * @param input_filename Path to the YAML input file, as given by the user.
 * @param mesh_filename The `mesh.filename` entry of the input file.
 * @return Path to the mesh file.
 */
std::string ResolveMeshPath(const std::string& input_filename,
                            const std::string& mesh_filename);

/**
 * @brief Parses YAML input text.
 *
 * Only checks that required keys are present and enum spellings are known;
 * it does not validate the values.
 *
 * @param yaml The YAML input. Taken by value because the parser edits it.
 * @return The parsed input parameters.
 * @throws Error If the text is not valid YAML or is missing a required key.
 */
InputParameters ParseInputString(std::string yaml);

/**
 * @brief Reads and parses a YAML input file.
 *
 * The mesh file name is resolved against the input file's directory (see
 * ResolveMeshPath()).
 *
 * @param filename Path to the YAML input file.
 * @return The parsed input parameters.
 * @throws Error If the file cannot be opened or ParseInputString() fails. The
 *   message is prefixed with `filename`.
 */
InputParameters ReadInputFile(const std::string& filename);

/**
 * @brief Checks the values of a parsed input.
 *
 * ParseInputString() calls this after reading every block, so a returned
 * InputParameters has already passed it. Run it again after editing an
 * InputParameters by hand.
 *
 * Checks each block (see the Check*Params() functions below), then checks that
 * every region names a defined material and, if it has one, a defined source,
 * and that every source has one strength for each energy group of the
 * materials.
 *
 * @param input_parameters The parameters to check.
 * @throws Error If any value is invalid. The message names the offending block
 *   and entry.
 */
void CheckInputParameters(const InputParameters& input_parameters);

/**
 * @brief Checks the `boundary_conditions` entries.
 *
 * Names must be unique and start with a lowercase letter followed by lowercase
 * letters, digits, and underscores (the mesh stores them as
 * `boundary:<name>`).
 *
 * @param boundary_params The boundaries to check.
 * @throws Error If a name is invalid or repeated.
 */
void CheckBoundaryParams(const std::vector<BoundaryParams>& boundary_params);

/**
 * @brief Checks the `materials` entries.
 *
 * Names must be valid and unique (see CheckBoundaryParams()). Each material
 * needs at least one energy group and one scattering moment, and every cross
 * section must be finite and non-negative. All materials must have the same
 * number of energy groups.
 *
 * @param material_params The materials to check.
 * @throws Error If any of the above is violated.
 */
void CheckMaterialParams(const std::vector<MaterialParams>& material_params);

/**
 * @brief Checks the `sources` entries.
 *
 * Names must be valid and unique (see CheckBoundaryParams()). Each source needs
 * at least one strength, and every strength must be finite and non-negative.
 * The strength count is compared with the materials' group count by
 * CheckInputParameters().
 *
 * @param source_params The sources to check.
 * @throws Error If any of the above is violated.
 */
void CheckSourceParams(const std::vector<SourceParams>& source_params);

/**
 * @brief Checks the `regions` entries.
 *
 * Names must be valid and unique (see CheckBoundaryParams()). Whether the
 * material and source names refer to defined entries is checked by
 * CheckInputParameters().
 *
 * @param region_params The regions to check.
 * @throws Error If any of the above is violated.
 */
void CheckRegionParams(const std::vector<RegionParams>& region_params);

/**
 * @brief Checks the `spatial` block.
 *
 * Gauss-Lobatto-Legendre elements need a polynomial order of at least 1,
 * because the element end points are nodes.
 *
 * @param spatial_params The spatial parameters to check.
 * @throws Error If `order` is less than 1.
 */
void CheckSpatialParams(const SpatialParams& spatial_params);

/**
 * @brief Checks the `solver` block.
 *
 * The tolerance must be finite and positive, and at least one iteration must be
 * allowed.
 *
 * @param solver_params The solver parameters to check.
 * @throws Error If the tolerance or iteration limit is invalid.
 */
void CheckSolverParams(const SolverParams& solver_params);

}  // namespace nekrt

#endif  // NEKRT_UTILS_INPUT_PARAMETERS_H_
