// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "utils/input_parameters.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <ryml.hpp>
#include <ryml_std.hpp>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

#include "utils/enums.h"
#include "utils/errors.h"

namespace nekrt {
namespace {

// ryml aborts by default. These handlers turn its errors into
// nekrt::Error. They are installed on the Tree rather than globally, so
// nothing outside this file is affected.
std::string ToString(ryml::csubstr s) { return std::string(s.str, s.len); }

[[noreturn]] void ThrowBasic(ryml::csubstr msg, const ryml::ErrorDataBasic&,
                             void*) {
  throw Error("YAML error: " + ToString(msg));
}

[[noreturn]] void ThrowParse(ryml::csubstr msg,
                             const ryml::ErrorDataParse& data, void*) {
  // ryml counts lines from 0 and reports npos when the line is unknown.
  const std::string line =
      data.ymlloc.line == ryml::npos
          ? ""
          : " at line " + std::to_string(data.ymlloc.line + 1);
  throw Error("YAML parse error" + line + ": " + ToString(msg));
}

[[noreturn]] void ThrowVisit(ryml::csubstr msg, const ryml::ErrorDataVisit&,
                             void*) {
  throw Error("YAML input error (missing or malformed key): " + ToString(msg));
}

ryml::Callbacks ThrowingCallbacks() {
  ryml::Callbacks callbacks = ryml::get_callbacks();
  callbacks.set_error_basic(ThrowBasic);
  callbacks.set_error_parse(ThrowParse);
  callbacks.set_error_visit(ThrowVisit);
  return callbacks;
}

// YAML spellings of each enum. A table is added together with the block that
// reads it.
template <typename E>
using Entry = std::pair<std::string_view, E>;

constexpr std::array kRunModeNames = {
    Entry<RunMode>{"fixed_source", RunMode::FixedSource}};

constexpr std::array kBoundaryTypes = {
    Entry<BoundaryType>{"vacuum", BoundaryType::Vacuum},
    Entry<BoundaryType>{"reflective", BoundaryType::Reflective}};

constexpr std::array kOutputFormats = {
    Entry<OutputFormat>{"vtu", OutputFormat::VTU}};

constexpr std::array kExportValues = {
    Entry<ExportValues>{"scalar_flux", ExportValues::ScalarFlux},
    Entry<ExportValues>{"angular_flux", ExportValues::AngularFlux}};

constexpr std::array kSourceTypes = {
    Entry<SourceType>{"volumetric", SourceType::Volumetric}};

constexpr std::array kSphericalQuadTypes = {Entry<SphericalQuadType>{
    "tensor_product", SphericalQuadType::TensorProduct}};

constexpr std::array kQuadSets = {
    Entry<QuadSetType>{"gauss_legendre", QuadSetType::GaussLegendre},
    Entry<QuadSetType>{"trapezoid", QuadSetType::Trapezoid},
    Entry<QuadSetType>{"gauss_lobatto_legendre",
                       QuadSetType::GaussLobattoLegendre}};

constexpr std::array kAllowedSpatialQuad = {Entry<QuadSetType>{
    "gauss_lobatto_legendre", QuadSetType::GaussLobattoLegendre}};

// The name to use for `node` in messages: its key, or for a list entry the key
// of the list it is in.
std::string KeyName(const ryml::ConstNodeRef& node) {
  if (node.has_key()) return ToString(node.key());
  if (node.has_parent() && node.parent().has_key()) {
    return ToString(node.parent().key());
  }
  return "value";
}

// Returns the node at `path` below `node`, e.g. {"problem", "mode"}. ryml's
// operator[] does not fail for a missing key, it returns an unreadable node
// that is undefined behavior to use, so every lookup goes through here. Throws
// an Error naming the full path if a key is missing.
ryml::ConstNodeRef Require(const ryml::ConstNodeRef& node,
                           std::initializer_list<std::string_view> path) {
  ryml::ConstNodeRef current = node;
  std::string full_path;
  for (const std::string_view key : path) {
    full_path += (full_path.empty() ? "" : ".") + std::string(key);
    if (current.is_map()) {
      current = current.find_child(ryml::csubstr(key.data(), key.size()));
    } else {
      current = ryml::ConstNodeRef();
    }
    if (!current.readable()) {
      // A list entry has no key of its own: name the list it is in.
      const bool in_list =
          !node.has_key() && node.has_parent() && node.parent().has_key();
      throw Error(
          "Missing required key '" + full_path + "'" +
          (in_list ? " in '" + ToString(node.parent().key()) + "'" : "") + ".");
    }
  }
  return current;
}

// Throws unless `node` is a YAML list.
void RequireSequence(const ryml::ConstNodeRef& node) {
  if (!node.is_seq()) throw Error("'" + KeyName(node) + "' must be a list.");
}

// Returns the enumerator whose YAML spelling is the scalar in `node`.
// Throws an Error that lists the available spellings if there is no match.
template <typename E, std::size_t N>
E ParseEnum(const ryml::ConstNodeRef& node,
            const std::array<Entry<E>, N>& table) {
  const std::string key = KeyName(node);
  if (!node.has_val()) throw Error("'" + key + "' must be a single value.");

  const std::string_view text(node.val().str, node.val().len);
  for (const auto& [name, enumerator] : table) {
    if (name == text) return enumerator;
  }

  std::string available;
  for (const auto& entry : table) {
    available += (available.empty() ? "" : ", ") + std::string(entry.first);
  }
  throw Error("Unknown " + key + " '" + std::string(text) +
              "'. Available: " + available + ".");
}

// The blocks allowed at the top level of the input file.
constexpr std::array<std::string_view, 11> kTopLevelKeys = {
    "version",   "problem", "mesh",    "boundary_conditions",
    "materials", "sources", "regions", "angular",
    "spatial",   "solver",  "output"};

// Throws on a top-level key that is not a known block. Every key inside a block
// is required, so a typo there already fails as a missing key. A typo at the
// top level would otherwise be ignored silently, for example `source:` instead
// of the optional `sources:`.
void CheckTopLevelKeys(const ryml::ConstNodeRef& root) {
  if (!root.is_map()) throw Error("The input file must be a map of blocks.");
  for (const ryml::ConstNodeRef block : root.children()) {
    const std::string_view key(block.key().str, block.key().len);
    bool known = false;
    for (const std::string_view allowed : kTopLevelKeys) {
      known = known || allowed == key;
    }
    if (known) continue;

    std::string available;
    for (const std::string_view allowed : kTopLevelKeys) {
      available += (available.empty() ? "" : ", ") + std::string(allowed);
    }
    throw Error("Unknown key '" + std::string(key) +
                "'. Available: " + available + ".");
  }
}

void ReadProblem(const ryml::ConstNodeRef& root, ProblemParams& problem) {
  Require(root, {"problem", "name"}).load(&problem.name);
  problem.run_mode =
      ParseEnum(Require(root, {"problem", "mode"}), kRunModeNames);
}

void ReadMesh(const ryml::ConstNodeRef& root, MeshParams& mesh) {
  Require(root, {"mesh", "filename"}).load(&mesh.filename);
}

// Reads a quadrature set from `node`. The input file does not give the
// integration bounds, so the caller passes them in for the set's role.
void ReadQuadSet(const ryml::ConstNodeRef& node, double min, double max,
                 QuadSetParams& quad) {
  quad.type = ParseEnum(Require(node, {"type"}), kQuadSets);
  Require(node, {"n_directions"}).load(&quad.n_points);
  NekRTError(quad.n_points < 1, "'n_directions' must be at least 1.");
  if (quad.type == QuadSetType::Trapezoid ||
      quad.type == QuadSetType::GaussLobattoLegendre)
    NekRTError(quad.n_points < 2,
               "Closed quadrature sets require at least two points.");
  quad.min = min;
  quad.max = max;
}

void ReadAngular(const ryml::ConstNodeRef& root, AngularParams& angular) {
  angular.quad_type =
      ParseEnum(Require(root, {"angular", "type"}), kSphericalQuadTypes);

  // Which keys are required depends on the quadrature type. Each type gets its
  // own case, and the compiler flags a type that is not handled here.
  switch (angular.quad_type) {
    case SphericalQuadType::TensorProduct:
      ReadQuadSet(Require(root, {"angular", "polar_quad_set"}), -1.0, 1.0,
                  angular.polar_quad_set);
      ReadQuadSet(Require(root, {"angular", "azimuthal_quad_set"}), 0.0,
                  2.0 * M_PI, angular.azimuthal_quad_set);
      angular.azimuthal_quad_set.is_periodic = true;
      break;
  }
}

void ReadSpatial(const ryml::ConstNodeRef& root, SpatialParams& spatial) {
  spatial.se_node_placement = ParseEnum(
      Require(root, {"spatial", "node_placement"}), kAllowedSpatialQuad);
  Require(root, {"spatial", "order"}).load(&spatial.order);
}

void ReadSourceIter(const ryml::ConstNodeRef& root,
                    SourceIterParams& si_params) {
  Require(root, {"solver", "source_iterations", "tolerance"})
      .load(&si_params.tolerance);
  Require(root, {"solver", "source_iterations", "max_iterations"})
      .load(&si_params.max_iterations);
}

void ReadSolver(const ryml::ConstNodeRef& root, SolverParams& solver) {
  ReadSourceIter(root, solver.source_iter_params);
  Require(root, {"solver", "gmres_angular_flux_degree"})
      .load(&solver.gmres_angular_flux_degree);
}

void ReadOutput(const ryml::ConstNodeRef& root, OutputParams& output) {
  output.output_format =
      ParseEnum(Require(root, {"output", "format"}), kOutputFormats);

  const ryml::ConstNodeRef values = Require(root, {"output", "export_values"});
  RequireSequence(values);
  for (const ryml::ConstNodeRef value : values.children()) {
    output.export_values.push_back(ParseEnum(value, kExportValues));
  }
}

void ReadBoundaries(const ryml::ConstNodeRef& root,
                    std::vector<BoundaryParams>& boundaries) {
  const ryml::ConstNodeRef list = Require(root, {"boundary_conditions"});
  RequireSequence(list);
  for (const ryml::ConstNodeRef entry : list.children()) {
    BoundaryParams& boundary = boundaries.emplace_back();
    Require(entry, {"name"}).load(&boundary.name);
    boundary.type = ParseEnum(Require(entry, {"type"}), kBoundaryTypes);
  }
}

// Flattens the YAML `scatter_xs[moment][from][to]` into one vector in that
// order (see MaterialParams::scatter_moments). Every moment must be a
// `num_groups` x `num_groups` matrix.
std::vector<double> FlattenScatter(
    const std::vector<std::vector<std::vector<double>>>& scatter,
    std::size_t num_groups, const std::string& material) {
  const std::string error =
      "Material '" + material + "': each scatter_xs moment must be a " +
      std::to_string(num_groups) + " x " + std::to_string(num_groups) +
      " matrix (one row per total_xs group).";
  std::vector<double> flat;
  flat.reserve(scatter.size() * num_groups * num_groups);
  for (const auto& moment : scatter) {
    NekRTError(moment.size() != num_groups, error);
    for (const auto& from_group : moment) {
      NekRTError(from_group.size() != num_groups, error);
      flat.insert(flat.end(), from_group.begin(), from_group.end());
    }
  }
  return flat;
}

void ReadMaterials(const ryml::ConstNodeRef& root,
                   std::vector<MaterialParams>& materials) {
  const ryml::ConstNodeRef list = Require(root, {"materials"});
  RequireSequence(list);
  for (const ryml::ConstNodeRef entry : list.children()) {
    MaterialParams& material = materials.emplace_back();
    Require(entry, {"name"}).load(&material.name);
    Require(entry, {"total_xs"}).load(&material.total_xs);

    std::vector<std::vector<std::vector<double>>> scatter;
    Require(entry, {"scatter_xs"}).load(&scatter);
    material.scatter_moments =
        FlattenScatter(scatter, material.total_xs.size(), material.name);
    Require(entry, {"nu"}).load(&material.nu);
    Require(entry, {"fission_xs"}).load(&material.fission_xs);
    Require(entry, {"chi"}).load(&material.chis);
  }
}

// The `sources` block is optional.
void ReadSources(const ryml::ConstNodeRef& root,
                 std::vector<SourceParams>& sources) {
  if (!root.has_child("sources")) return;
  const ryml::ConstNodeRef list = Require(root, {"sources"});
  RequireSequence(list);
  for (const ryml::ConstNodeRef entry : list.children()) {
    SourceParams& source = sources.emplace_back();
    Require(entry, {"name"}).load(&source.name);
    source.type = ParseEnum(Require(entry, {"type"}), kSourceTypes);
    Require(entry, {"strength"}).load(&source.strengths);
  }
}

void ReadRegions(const ryml::ConstNodeRef& root,
                 std::vector<RegionParams>& regions) {
  const ryml::ConstNodeRef list = Require(root, {"regions"});
  RequireSequence(list);
  for (const ryml::ConstNodeRef entry : list.children()) {
    RegionParams& region = regions.emplace_back();
    Require(entry, {"name"}).load(&region.name);
    Require(entry, {"material"}).load(&region.material_name);
    if (!entry.has_child("source")) continue;
    entry.find_child("source").load(&region.source_name);
  }
}

}  // namespace

InputParameters ParseInputString(std::string yaml) {
  // The tree holds views into `yaml`, so `yaml` must outlive it.
  ryml::Tree tree(ThrowingCallbacks());
  ryml::parse_in_place(ryml::to_substr(yaml), &tree);
  ryml::ConstNodeRef root = tree.crootref();
  if (root.is_stream()) {
    // The file starts with `---`, so the root holds the documents.
    NekRTError(root.num_children() != 1,
               "Input file must contain exactly one YAML document.");
    root = root.first_child();
  }

  CheckTopLevelKeys(root);

  int version = -1;
  Require(root, {"version"}).load(&version);
  NekRTError(version != 0, "Input file must be version 0.");

  InputParameters input_params;
  ReadProblem(root, input_params.problem_params);
  ReadMesh(root, input_params.mesh_params);
  ReadBoundaries(root, input_params.boundaries);
  ReadMaterials(root, input_params.materials);
  ReadSources(root, input_params.sources);
  ReadRegions(root, input_params.regions);
  ReadAngular(root, input_params.angular_params);
  ReadSpatial(root, input_params.spatial_params);
  ReadSolver(root, input_params.solver_params);
  ReadOutput(root, input_params.output_params);

  CheckInputParameters(input_params);

  return input_params;
}

InputParameters ReadInputFile(const std::string& filename) {
  std::ifstream input_file(filename, std::ios::binary);
  NekRTError(!input_file, "Failed to open yaml input file '" + filename + "'.");

  std::string contents((std::istreambuf_iterator<char>(input_file)),
                       std::istreambuf_iterator<char>());

  InputParameters input_params;
  try {
    input_params = ParseInputString(std::move(contents));
  } catch (const Error& e) {
    throw Error(filename + ": " + e.what());
  }
  input_params.mesh_params.filename =
      ResolveMeshPath(filename, input_params.mesh_params.filename);
  return input_params;
}

std::string ResolveMeshPath(const std::string& input_filename,
                            const std::string& mesh_filename) {
  // operator/ returns the right-hand side when it is absolute, and adds no
  // separator when the left-hand side is empty.
  return (std::filesystem::path(input_filename).parent_path() / mesh_filename)
      .string();
}

namespace {

bool IsNameStart(char c) { return c >= 'a' && c <= 'z'; }
bool IsNameChar(char c) {
  return IsNameStart(c) || (c >= '0' && c <= '9') || c == '_';
}

// Names are stored in the mesh as 'boundary:<name>' and 'region:<name>', so
// they cannot contain a colon.
void CheckName(std::string_view block, const std::string& name) {
  bool valid = !name.empty() && IsNameStart(name.front());
  for (const char c : name) valid = valid && IsNameChar(c);
  NekRTError(!valid, "Invalid name '" + name + "' in '" + std::string(block) +
                         "'. Names must start with a lowercase letter and "
                         "contain only lowercase letters, digits, and "
                         "underscores.");
}

// Checks every name in `entries` and that none is repeated.
template <typename T>
void CheckNames(std::string_view block, const std::vector<T>& entries) {
  std::unordered_set<std::string_view> seen_names;
  for (const T& entry : entries) {
    CheckName(block, entry.name);
    NekRTError(
        !seen_names.insert(entry.name).second,
        "Duplicate name '" + entry.name + "' in '" + std::string(block) + "'.");
  }
}

// Whether any of `entries` has the name `name`.
template <typename T>
bool HasEntryNamed(const std::vector<T>& entries, const std::string& name) {
  return std::ranges::any_of(
      entries, [&name](const T& entry) { return entry.name == name; });
}

// NaN compares false against everything, so test for the valid range instead
// of the invalid one.
void CheckFiniteNonNegative(const std::string& what, double value) {
  NekRTError(
      !(std::isfinite(value) && value >= 0.0),
      what + " = " + std::to_string(value) + " must be finite and >= 0.");
}

}  // namespace

void CheckInputParameters(const InputParameters& input_parameters) {
  CheckBoundaryParams(input_parameters.boundaries);
  CheckMaterialParams(input_parameters.materials);
  CheckSourceParams(input_parameters.sources);
  CheckRegionParams(input_parameters.regions);
  CheckSpatialParams(input_parameters.spatial_params);
  CheckSolverParams(input_parameters.solver_params);

  // Regions refer to materials and sources by name.
  for (const RegionParams& region : input_parameters.regions) {
    const std::string prefix = "Region '" + region.name + "': ";
    NekRTError(!HasEntryNamed(input_parameters.materials, region.material_name),
               prefix + "material '" + region.material_name +
                   "' is not in 'materials'.");
    NekRTError(
        !region.source_name.empty() &&
            !HasEntryNamed(input_parameters.sources, region.source_name),
        prefix + "source '" + region.source_name + "' is not in 'sources'.");
  }

  // The materials fix the number of energy groups: sources need one strength
  // for each.
  if (input_parameters.materials.empty()) return;
  const std::size_t num_groups =
      input_parameters.materials.front().total_xs.size();
  for (const SourceParams& source : input_parameters.sources) {
    NekRTError(source.strengths.size() != num_groups,
               "Source '" + source.name + "' has " +
                   std::to_string(source.strengths.size()) +
                   " strengths, but the materials have " +
                   std::to_string(num_groups) +
                   " energy groups. One strength per group is "
                   "required.");
  }
}

void CheckBoundaryParams(const std::vector<BoundaryParams>& boundary_params) {
  CheckNames("boundary_conditions", boundary_params);
}

void CheckMaterialParams(const std::vector<MaterialParams>& material_params) {
  CheckNames("materials", material_params);
  NekRTError(material_params.size() < 1,
             "At least one material must be present in simulation.");

  for (const MaterialParams& material : material_params) {
    const std::string prefix = "Material '" + material.name + "': ";
    const std::size_t num_groups = material.total_xs.size();
    NekRTError(num_groups == 0,
               prefix + "total_xs must have at least one group.");
    NekRTError(material.scatter_moments.empty(),
               prefix + "scatter_xs must have at least one moment.");

    for (std::size_t group = 0; group < num_groups; ++group) {
      CheckFiniteNonNegative(prefix + "total_xs[" + std::to_string(group) + "]",
                             material.total_xs[group]);
    }

    // scatter_moments is [moment][from][to], flattened (see MaterialParams).
    for (std::size_t i = 0; i < material.scatter_moments.size(); ++i) {
      CheckFiniteNonNegative(prefix + "scatter_xs[" +
                                 std::to_string(i / (num_groups * num_groups)) +
                                 "][" +
                                 std::to_string((i / num_groups) % num_groups) +
                                 "][" + std::to_string(i % num_groups) + "]",
                             material.scatter_moments[i]);
    }

    NekRTError(material.fission_xs.size() != num_groups,
               prefix +
                   "fission_xs must have the same number of groups as "
                   "total_xs.");
    NekRTError(material.nu.size() != num_groups,
               prefix + "nu must have the same number of groups as total_xs.");
    NekRTError(material.chis.size() != num_groups,
               prefix + "chi must have the same number of groups as total_xs.");

    if (!material.fission_xs.empty()) {
      for (auto group = 0; group < num_groups; group++) {
        CheckFiniteNonNegative(
            prefix + "fission_xs[" + std::to_string(group) + "]",
            material.fission_xs[group]);
        CheckFiniteNonNegative(prefix + "nu[" + std::to_string(group) + "]",
                               material.nu[group]);
        CheckFiniteNonNegative(prefix + "chi[" + std::to_string(group) + "]",
                               material.chis[group]);
      }
    }

    NekRTError(num_groups != material_params.front().total_xs.size(),
               prefix + "has " + std::to_string(num_groups) +
                   " energy groups, but '" + material_params.front().name +
                   "' has " +
                   std::to_string(material_params.front().total_xs.size()) +
                   ". All materials must have the same number of groups.");
  }
}

void CheckSourceParams(const std::vector<SourceParams>& source_params) {
  CheckNames("sources", source_params);

  for (const SourceParams& source : source_params) {
    const std::string prefix = "Source '" + source.name + "': ";
    NekRTError(source.strengths.empty(),
               prefix + "strength must have at least one group.");
    for (std::size_t group = 0; group < source.strengths.size(); ++group) {
      CheckFiniteNonNegative(prefix + "strength[" + std::to_string(group) + "]",
                             source.strengths[group]);
    }
  }
}

void CheckRegionParams(const std::vector<RegionParams>& region_params) {
  CheckNames("regions", region_params);
}

void CheckSpatialParams(const SpatialParams& spatial_params) {
  NekRTError(spatial_params.order < 1,
             "`spatial.order` is " + std::to_string(spatial_params.order) +
                 ", but the polynomial order must be at least 1.");
}

void CheckSolverParams(const SolverParams& solver_params) {
  const SourceIterParams& source_iter = solver_params.source_iter_params;
  NekRTError(
      !(std::isfinite(source_iter.tolerance) && source_iter.tolerance > 0.0),
      "`solver.source_iterations.tolerance` = " +
          std::to_string(source_iter.tolerance) +
          " must be finite and greater than 0.");
  NekRTError(source_iter.max_iterations < 1,
             "`solver.source_iterations.max_iterations` must be at "
             "least 1.");
  NekRTError(solver_params.gmres_angular_flux_degree < 0,
             "solver.gmres_angular_flux_degree must be at least 0.");
}

}  // namespace nekrt
