// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include "utils/input_parameters.h"

#include <gtest/gtest.h>

#include <fstream>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

#include "utils/errors.h"

namespace nekrt {

// A complete two-group input.
constexpr char kValidYaml[] = R"(version: 0
problem:
  name: test
  mode: fixed_source
mesh:
  filename: lathrop.msh
boundary_conditions:
  - name: outer_wall
    type: vacuum
  - name: reflective_wall
    type: reflective
materials:
  - name: fuel
    total_xs: [0.75, 1.5]
    scatter_xs: [[[0.1, 0.2], [0.3, 0.4]]]
    nu: [0, 0]
    fission_xs: [1.0, 0]
    chi: [0.0, 1.0]
  - name: moderator
    total_xs: [2.0, 3.0]
    scatter_xs: [[[0.5, 0.6], [0.7, 0.8]]]
    nu: [0, 0]
    fission_xs: [0, 0]
    chi: [0.0, 0.0]
sources:
  - name: square_source
    type: volumetric
    strength: [0.25, 0]
regions:
  - name: fuel_region
    material: fuel
    source: square_source
  - name: moderator_region
    material: moderator
angular:
  type: tensor_product
  polar_quad_set: { type: gauss_legendre, n_directions: 4 }
  azimuthal_quad_set: { type: trapezoid, n_directions: 6 }
spatial:
  node_placement: gauss_lobatto_legendre
  order: 2
solver:
  gmres_angular_flux_degree: 0
  source_iterations:
    tolerance: 1.0e-6
    max_iterations: 50
output:
  format: vtu
  export_values: [scalar_flux, angular_flux]
)";

// Returns kValidYaml with the first occurrence of `from` replaced by `to`.
std::string Modified(const std::string& from, const std::string& to) {
  std::string yaml = kValidYaml;
  const std::size_t pos = yaml.find(from);
  EXPECT_NE(pos, std::string::npos) << "test bug: '" << from << "' not found";
  if (pos != std::string::npos) yaml.replace(pos, from.size(), to);
  return yaml;
}

// Returns the message of the Error thrown by parsing `yaml`, or fails.
std::string ParseErrorMessage(const std::string& yaml) {
  try {
    ParseInputString(yaml);
  } catch (const Error& e) {
    return e.what();
  }
  ADD_FAILURE() << "expected an Error";
  return "";
}

TEST(InputParameters, ReadsProblemAndMesh) {
  const InputParameters input = ParseInputString(kValidYaml);
  EXPECT_EQ(input.problem_params.name, "test");
  EXPECT_EQ(input.problem_params.run_mode, RunMode::FixedSource);
  EXPECT_EQ(input.mesh_params.filename, "lathrop.msh");
}

TEST(InputParameters, ReadsAngularTensorProduct) {
  const AngularParams& angular = ParseInputString(kValidYaml).angular_params;
  EXPECT_EQ(angular.quad_type, SphericalQuadType::TensorProduct);

  EXPECT_EQ(angular.polar_quad_set.type, QuadSetType::GaussLegendre);
  EXPECT_EQ(angular.polar_quad_set.n_points, 4u);
  EXPECT_DOUBLE_EQ(angular.polar_quad_set.min, -1.0);
  EXPECT_DOUBLE_EQ(angular.polar_quad_set.max, 1.0);
  EXPECT_FALSE(angular.polar_quad_set.is_periodic);

  EXPECT_EQ(angular.azimuthal_quad_set.type, QuadSetType::Trapezoid);
  EXPECT_EQ(angular.azimuthal_quad_set.n_points, 6u);
  EXPECT_DOUBLE_EQ(angular.azimuthal_quad_set.min, 0.0);
  EXPECT_DOUBLE_EQ(angular.azimuthal_quad_set.max, 2.0 * std::numbers::pi);
  // The azimuth is periodic, so 0 and 2 pi are the same direction.
  EXPECT_TRUE(angular.azimuthal_quad_set.is_periodic);
}

TEST(InputParameters, TensorProductRequiresBothQuadSets) {
  const std::string polar = ParseErrorMessage(Modified(
      "  polar_quad_set: { type: gauss_legendre, n_directions: 4 }\n", ""));
  EXPECT_NE(polar.find("'angular.polar_quad_set'"), std::string::npos) << polar;

  const std::string azimuthal = ParseErrorMessage(Modified(
      "  azimuthal_quad_set: { type: trapezoid, n_directions: 6 }\n", ""));
  EXPECT_NE(azimuthal.find("'angular.azimuthal_quad_set'"), std::string::npos)
      << azimuthal;
}

TEST(InputParameters, UnknownQuadSetTypeListsAvailableValues) {
  const std::string what =
      ParseErrorMessage(Modified("type: trapezoid", "type: bogus"));
  EXPECT_NE(what.find("bogus"), std::string::npos) << what;
  EXPECT_NE(what.find("gauss_legendre, trapezoid"), std::string::npos) << what;
}

TEST(InputParameters, QuadSetNeedsAtLeastOneDirection) {
  EXPECT_THROW(ParseInputString(Modified("n_directions: 4", "n_directions: 0")),
               Error);
  EXPECT_THROW(
      ParseInputString(Modified("n_directions: 4", "n_directions: -1")), Error);
}

// A closed rule has a node at each end of the interval.
TEST(InputParameters, ClosedPolarQuadSetNeedsTwoDirections) {
  for (const std::string type : {"trapezoid", "gauss_lobatto_legendre"}) {
    const std::string set = "{ type: " + type + ", n_directions: ";
    EXPECT_THROW(ParseInputString(Modified(
                     "{ type: gauss_legendre, n_directions: 4", set + "1")),
                 Error)
        << type;
    EXPECT_NO_THROW(ParseInputString(
        Modified("{ type: gauss_legendre, n_directions: 4", set + "2")))
        << type;
  }
  EXPECT_NO_THROW(
      ParseInputString(Modified("n_directions: 4", "n_directions: 1")));
}

TEST(InputParameters, QuadSetMissingNDirectionsThrows) {
  const std::string what = ParseErrorMessage(Modified(
      "{ type: gauss_legendre, n_directions: 4 }", "{ type: gauss_legendre }"));
  EXPECT_NE(what.find("'n_directions'"), std::string::npos) << what;
}

TEST(InputParameters, ReadsNumbers) {
  const InputParameters input = ParseInputString(kValidYaml);
  EXPECT_EQ(input.spatial_params.order, 2u);
  EXPECT_EQ(input.spatial_params.se_node_placement,
            QuadSetType::GaussLobattoLegendre);
  EXPECT_DOUBLE_EQ(input.solver_params.source_iter_params.tolerance, 1.0e-6);
  EXPECT_EQ(input.solver_params.source_iter_params.max_iterations, 50u);
  EXPECT_EQ(input.solver_params.gmres_angular_flux_degree, 0);
}

TEST(InputParameters, GmresAngularFluxDegreeIsRequired) {
  const std::string what =
      ParseErrorMessage(Modified("  gmres_angular_flux_degree: 0\n", ""));
  EXPECT_NE(what.find("'solver.gmres_angular_flux_degree'"), std::string::npos)
      << what;
}

TEST(InputParameters, ReadsExportValuesInOrder) {
  const InputParameters input = ParseInputString(kValidYaml);
  EXPECT_EQ(input.output_params.output_format, OutputFormat::VTU);
  ASSERT_EQ(input.output_params.export_values.size(), 2u);
  EXPECT_EQ(input.output_params.export_values[0], ExportValues::ScalarFlux);
  EXPECT_EQ(input.output_params.export_values[1], ExportValues::AngularFlux);
}

TEST(InputParameters, BadExportValueNamesTheList) {
  const std::string what = ParseErrorMessage(
      Modified("[scalar_flux, angular_flux]", "[scalar_flux, bogus]"));
  EXPECT_NE(what.find("export_values"), std::string::npos) << what;
  EXPECT_NE(what.find("bogus"), std::string::npos) << what;
  EXPECT_NE(what.find("angular_flux"), std::string::npos) << what;
}

TEST(InputParameters, ExportValuesMustBeAList) {
  const std::string what =
      ParseErrorMessage(Modified("[scalar_flux, angular_flux]", "scalar_flux"));
  EXPECT_NE(what.find("export_values"), std::string::npos) << what;
  EXPECT_NE(what.find("list"), std::string::npos) << what;
}

TEST(InputParameters, ReadsBoundariesInOrder) {
  const InputParameters input = ParseInputString(kValidYaml);
  ASSERT_EQ(input.boundaries.size(), 2u);
  EXPECT_EQ(input.boundaries[0].name, "outer_wall");
  EXPECT_EQ(input.boundaries[0].type, BoundaryType::Vacuum);
  EXPECT_EQ(input.boundaries[1].name, "reflective_wall");
  EXPECT_EQ(input.boundaries[1].type, BoundaryType::Reflective);
}

TEST(InputParameters, ReadsMaterialsAndFlattensScatter) {
  const InputParameters input = ParseInputString(kValidYaml);
  ASSERT_EQ(input.materials.size(), 2u);
  EXPECT_EQ(input.materials[0].name, "fuel");
  EXPECT_EQ(input.materials[0].total_xs, (std::vector<double>{0.75, 1.5}));
  // [moment][from][to] flattened row-major.
  EXPECT_EQ(input.materials[0].scatter_moments,
            (std::vector<double>{0.1, 0.2, 0.3, 0.4}));
  EXPECT_EQ(input.materials[1].name, "moderator");
  EXPECT_EQ(input.materials[1].scatter_moments,
            (std::vector<double>{0.5, 0.6, 0.7, 0.8}));

  EXPECT_EQ(input.materials[0].nu, (std::vector<double>{0.0, 0.0}));
  EXPECT_EQ(input.materials[0].fission_xs, (std::vector<double>{1.0, 0.0}));
  EXPECT_EQ(input.materials[0].chis, (std::vector<double>{0.0, 1.0}));
  EXPECT_EQ(input.materials[1].nu, (std::vector<double>{0.0, 0.0}));
  EXPECT_EQ(input.materials[1].fission_xs, (std::vector<double>{0.0, 0.0}));
  EXPECT_EQ(input.materials[1].chis, (std::vector<double>{0.0, 0.0}));
}

TEST(InputParameters, RaggedScatterThrows) {
  const std::string what = ParseErrorMessage(
      Modified("[[[0.1, 0.2], [0.3, 0.4]]]", "[[[0.1, 0.2], [0.3]]]"));
  EXPECT_NE(what.find("fuel"), std::string::npos) << what;
  EXPECT_NE(what.find("scatter_xs"), std::string::npos) << what;
}

TEST(InputParameters, ScatterGroupCountMustMatchTotalXs) {
  EXPECT_THROW(
      ParseInputString(Modified("[[[0.1, 0.2], [0.3, 0.4]]]", "[[[0.1]]]")),
      Error);
}

TEST(InputParameters, ReadsSources) {
  const InputParameters input = ParseInputString(kValidYaml);
  ASSERT_EQ(input.sources.size(), 1u);
  EXPECT_EQ(input.sources[0].name, "square_source");
  EXPECT_EQ(input.sources[0].type, SourceType::Volumetric);
  EXPECT_EQ(input.sources[0].strengths, (std::vector<double>{0.25, 0.0}));
}

TEST(InputParameters, ReadsRegions) {
  const InputParameters input = ParseInputString(kValidYaml);
  ASSERT_EQ(input.regions.size(), 2u);
  EXPECT_EQ(input.regions[0].name, "fuel_region");
  EXPECT_EQ(input.regions[0].material_name, "fuel");
  EXPECT_EQ(input.regions[0].source_name, "square_source");
  EXPECT_EQ(input.regions[1].name, "moderator_region");
  EXPECT_EQ(input.regions[1].material_name, "moderator");
  EXPECT_TRUE(input.regions[1].source_name.empty());
}

TEST(InputParameters, SourcesBlockIsOptional) {
  std::string yaml = Modified(
      "sources:\n  - name: square_source\n    type: volumetric\n"
      "    strength: [0.25, 0]\n",
      "");
  // Without sources, no region may name one.
  const std::string region_source = "    source: square_source\n";
  yaml.erase(yaml.find(region_source), region_source.size());
  EXPECT_TRUE(ParseInputString(yaml).sources.empty());
}

TEST(InputParameters, CreateNameIndexMapKeepsInputOrder) {
  const InputParameters input = ParseInputString(kValidYaml);
  const auto region_ids = CreateNameIndexMap(input.regions);
  ASSERT_EQ(region_ids.size(), 2u);
  EXPECT_EQ(region_ids.at("fuel_region"), 0);
  EXPECT_EQ(region_ids.at("moderator_region"), 1);
}

TEST(InputParameters, ResolveMeshPathIsRelativeToInputFile) {
  EXPECT_EQ(ResolveMeshPath("examples/lathrop/lathrop.yaml", "lathrop.msh"),
            "examples/lathrop/lathrop.msh");
  EXPECT_EQ(ResolveMeshPath("/runs/lathrop.yaml", "meshes/lathrop.msh"),
            "/runs/meshes/lathrop.msh");
}

// An input file given without a directory must not resolve to the root
// directory ("/lathrop.msh").
TEST(InputParameters, ResolveMeshPathWithBareInputFilename) {
  EXPECT_EQ(ResolveMeshPath("lathrop.yaml", "lathrop.msh"), "lathrop.msh");
}

TEST(InputParameters, ResolveMeshPathKeepsAbsoluteMeshPath) {
  EXPECT_EQ(ResolveMeshPath("examples/lathrop.yaml", "/data/lathrop.msh"),
            "/data/lathrop.msh");
}

TEST(InputParameters, UnknownEnumValueListsAvailableValues) {
  const std::string what =
      ParseErrorMessage(Modified("mode: fixed_source", "mode: bogus"));
  EXPECT_NE(what.find("bogus"), std::string::npos);
  EXPECT_NE(what.find("fixed_source"), std::string::npos);
}

TEST(InputParameters, NonScalarEnumValueThrows) {
  const std::string what =
      ParseErrorMessage(Modified("mode: fixed_source", "mode: [a, b]"));
  EXPECT_NE(what.find("mode"), std::string::npos);
  EXPECT_NE(what.find("single value"), std::string::npos);
}

TEST(InputParameters, NonNumericValueThrows) {
  EXPECT_THROW(
      ParseInputString(Modified("tolerance: 1.0e-6", "tolerance: abc")), Error);
}

TEST(InputParameters, NegativeUnsignedValueThrows) {
  EXPECT_THROW(
      ParseInputString(Modified("max_iterations: 50", "max_iterations: -1")),
      Error);
}

TEST(InputParameters, WrongVersionThrows) {
  const std::string what =
      ParseErrorMessage(Modified("version: 0", "version: 1"));
  EXPECT_NE(what.find("version 0"), std::string::npos) << what;
}

TEST(InputParameters, MissingKeyThrows) {
  EXPECT_THROW(ParseInputString("version: 0\nproblem:\n  name: x\n"), Error);
}

TEST(InputParameters, MissingKeyNamesTheFullPath) {
  const std::string what =
      ParseErrorMessage(Modified("  mode: fixed_source\n", ""));
  EXPECT_NE(what.find("'problem.mode'"), std::string::npos) << what;
}

TEST(InputParameters, MissingKeyInListEntryNamesTheList) {
  const std::string what =
      ParseErrorMessage(Modified("    total_xs: [0.75, 1.5]\n", ""));
  EXPECT_NE(what.find("'total_xs'"), std::string::npos) << what;
  EXPECT_NE(what.find("'materials'"), std::string::npos) << what;
}

TEST(InputParameters, UnknownTopLevelKeyThrows) {
  // A typo in the optional `sources` block would otherwise drop the sources.
  const std::string what =
      ParseErrorMessage(Modified("\nsources:\n", "\nsource:\n"));
  EXPECT_NE(what.find("Unknown key 'source'"), std::string::npos) << what;
  EXPECT_NE(what.find("sources"), std::string::npos) << what;
}

TEST(InputParameters, TopLevelMustBeAMap) {
  EXPECT_THROW(ParseInputString("- a\n- b\n"), Error);
  EXPECT_THROW(ParseInputString("just a string\n"), Error);
}

TEST(InputParameters, MalformedYamlThrowsInsteadOfAborting) {
  EXPECT_THROW(ParseInputString("problem: [unclosed\n"), Error);
}

TEST(InputParameters, ParseErrorLineNumberIsOneBased) {
  // ryml numbers lines from 0 and reports where the parser stopped, which is
  // the end of the buffer (line 5 counting from 1) for an unclosed bracket.
  const std::string what = ParseErrorMessage("a: 1\nb: 2\nc: [x\nd: 4\n");
  EXPECT_NE(what.find("at line 5:"), std::string::npos) << what;
}

TEST(InputParameters, ReadsFileAndPrefixesErrorsWithFilename) {
  const std::string good = testing::TempDir() + "good.yaml";
  std::ofstream(good) << kValidYaml;
  const InputParameters input = ReadInputFile(good);
  EXPECT_EQ(input.problem_params.name, "test");
  EXPECT_EQ(input.mesh_params.filename, ResolveMeshPath(good, "lathrop.msh"));

  const std::string bad = testing::TempDir() + "bad.yaml";
  std::ofstream(bad) << "version: 0\nproblem:\n  name: x\n";
  try {
    ReadInputFile(bad);
    FAIL() << "expected an Error";
  } catch (const Error& e) {
    EXPECT_NE(std::string(e.what()).find("bad.yaml"), std::string::npos);
  }
}

// Keeps the shipped example in sync with the parser.
TEST(InputParameters, ReadsLathropExample) {
  const InputParameters input = ReadInputFile(
      std::string(TEST_DIR) + "/../examples/lathrop/lathrop.yaml");
  EXPECT_EQ(input.problem_params.name, "lathrop");
  EXPECT_EQ(input.boundaries.size(), 2u);
  ASSERT_EQ(input.materials.size(), 1u);
  EXPECT_EQ(input.materials[0].total_xs, (std::vector<double>{0.75}));
  EXPECT_EQ(input.materials[0].scatter_moments, (std::vector<double>{0.5}));
  EXPECT_EQ(input.materials[0].nu, (std::vector<double>{0.0}));
  EXPECT_EQ(input.materials[0].fission_xs, (std::vector<double>{0.0}));
  EXPECT_EQ(input.materials[0].chis, (std::vector<double>{1.0}));
  EXPECT_EQ(input.solver_params.gmres_angular_flux_degree, 1);
  ASSERT_EQ(input.sources.size(), 1u);
  ASSERT_EQ(input.sources[0].strengths.size(), 1u);
  // Source strengths are totals over all angles (n/cm^3/s).
  EXPECT_DOUBLE_EQ(input.sources[0].strengths[0], 1.0);
  EXPECT_EQ(input.angular_params.polar_quad_set.n_points, 4u);
  EXPECT_EQ(input.angular_params.azimuthal_quad_set.n_points, 4u);
  EXPECT_EQ(input.spatial_params.order, 2u);
  EXPECT_EQ(input.output_params.export_values,
            (std::vector<ExportValues>{ExportValues::ScalarFlux}));
}

TEST(InputParameters, AcceptsDocumentMarkers) {
  EXPECT_EQ(ParseInputString(std::string("---\n") + kValidYaml + "...\n")
                .problem_params.name,
            "test");
}

TEST(InputParameters, RejectsMultipleDocuments) {
  EXPECT_THROW(ParseInputString(std::string("---\n") + kValidYaml + "---\n" +
                                kValidYaml),
               Error);
}

TEST(InputParameters, MissingFileThrows) {
  EXPECT_THROW(ReadInputFile(testing::TempDir() + "does_not_exist.yaml"),
               Error);
}

// ---- Value checks ----

// Expects parsing `yaml` to throw an Error whose message contains each of
// `parts`.
void ExpectParseErrorContains(const std::string& yaml,
                              std::initializer_list<std::string> parts) {
  const std::string what = ParseErrorMessage(yaml);
  for (const std::string& part : parts) {
    EXPECT_NE(what.find(part), std::string::npos)
        << "missing '" << part << "' in: " << what;
  }
}

TEST(InputChecks, DuplicateBoundaryNameThrows) {
  ExpectParseErrorContains(
      Modified("name: reflective_wall", "name: outer_wall"),
      {"Duplicate name 'outer_wall'", "boundary_conditions"});
}

TEST(InputChecks, DuplicateMaterialNameThrows) {
  ExpectParseErrorContains(Modified("name: moderator", "name: fuel"),
                           {"Duplicate name 'fuel'", "materials"});
}

TEST(InputChecks, DuplicateSourceNameThrows) {
  ExpectParseErrorContains(
      Modified("    strength: [0.25, 0]\n",
               "    strength: [0.25, 0]\n"
               "  - name: square_source\n    type: volumetric\n"
               "    strength: [1, 1]\n"),
      {"Duplicate name 'square_source'", "sources"});
}

TEST(InputChecks, InvalidNamesThrow) {
  ExpectParseErrorContains(Modified("name: fuel", "name: Fuel"),
                           {"Invalid name 'Fuel'", "materials"});
  // The mesh stores names as 'boundary:<name>', so a colon is not allowed.
  ExpectParseErrorContains(Modified("name: outer_wall", "name: \"outer:wall\""),
                           {"Invalid name 'outer:wall'"});
  ExpectParseErrorContains(Modified("name: fuel", "name: 1fuel"),
                           {"Invalid name '1fuel'"});
  ExpectParseErrorContains(Modified("name: fuel", "name: \"\""),
                           {"Invalid name ''"});
}

TEST(InputChecks, NegativeTotalXsNamesMaterialAndGroup) {
  ExpectParseErrorContains(
      Modified("total_xs: [0.75, 1.5]", "total_xs: [0.75, -1.5]"),
      {"Material 'fuel'", "total_xs[1]", "must be finite and >= 0"});
}

TEST(InputChecks, NegativeScatterNamesMaterialAndIndex) {
  ExpectParseErrorContains(
      Modified("[[[0.1, 0.2], [0.3, 0.4]]]", "[[[0.1, 0.2], [0.3, -0.4]]]"),
      {"Material 'fuel'", "scatter_xs[0][1][1]"});
}

TEST(InputChecks, MaterialsMustHaveTheSameNumberOfGroups) {
  ExpectParseErrorContains(
      Modified("    total_xs: [2.0, 3.0]\n"
               "    scatter_xs: [[[0.5, 0.6], [0.7, 0.8]]]\n",
               "    total_xs: [2.0]\n    scatter_xs: [[[0.5]]]\n"),
      {"Material 'moderator'", "same number of groups"});
}

TEST(InputChecks, FissionDataMustMatchGroupCount) {
  ExpectParseErrorContains(Modified("nu: [0, 0]", "nu: [0]"),
                           {"Material 'fuel'", "nu", "same number of groups"});
  ExpectParseErrorContains(
      Modified("fission_xs: [1.0, 0]", "fission_xs: [1.0]"),
      {"Material 'fuel'", "fission_xs", "same number of groups"});
  ExpectParseErrorContains(Modified("chi: [0.0, 1.0]", "chi: [0.0, 1.0, 0.0]"),
                           {"Material 'fuel'", "chi", "same number of groups"});
}

TEST(InputChecks, DuplicateRegionNameThrows) {
  ExpectParseErrorContains(
      Modified("name: moderator_region", "name: fuel_region"),
      {"Duplicate name 'fuel_region'", "regions"});
}

TEST(InputChecks, InvalidRegionNameThrows) {
  ExpectParseErrorContains(Modified("name: fuel_region", "name: Fuel"),
                           {"Invalid name 'Fuel'", "regions"});
}

TEST(InputChecks, RegionMaterialMustExist) {
  ExpectParseErrorContains(
      Modified("    material: moderator\n", "    material: water\n"),
      {"Region 'moderator_region'", "material 'water'", "not in 'materials'"});
}

TEST(InputChecks, RegionSourceMustExist) {
  ExpectParseErrorContains(
      Modified("source: square_source", "source: point_source"),
      {"Region 'fuel_region'", "source 'point_source'", "not in 'sources'"});
}

TEST(InputChecks, SourceStrengthCountMustMatchGroups) {
  ExpectParseErrorContains(
      Modified("strength: [0.25, 0]", "strength: [0.25]"),
      {"Source 'square_source'", "1 strengths", "2 energy groups"});
}

TEST(InputChecks, NegativeSourceStrengthThrows) {
  ExpectParseErrorContains(
      Modified("strength: [0.25, 0]", "strength: [0.25, -1]"),
      {"Source 'square_source'", "strength[1]", "must be finite and >= 0"});
}

TEST(InputChecks, OrderBelowOneThrows) {
  ExpectParseErrorContains(Modified("order: 2", "order: 0"),
                           {"order", "at least 1"});
}

TEST(InputChecks, InvalidSolverSettingsThrow) {
  ExpectParseErrorContains(Modified("tolerance: 1.0e-6", "tolerance: 0"),
                           {"tolerance", "greater than 0"});
  ExpectParseErrorContains(Modified("tolerance: 1.0e-6", "tolerance: -1.0e-6"),
                           {"tolerance", "greater than 0"});
  ExpectParseErrorContains(Modified("max_iterations: 50", "max_iterations: 0"),
                           {"max_iterations", "at least 1"});
  ExpectParseErrorContains(
      Modified("gmres_angular_flux_degree: 0", "gmres_angular_flux_degree: -1"),
      {"solver.gmres_angular_flux_degree"});
}

TEST(InputChecks, ValidInputPassesEveryCheck) {
  const InputParameters input = ParseInputString(kValidYaml);
  EXPECT_NO_THROW(CheckInputParameters(input));
  EXPECT_NO_THROW(CheckBoundaryParams(input.boundaries));
  EXPECT_NO_THROW(CheckMaterialParams(input.materials));
  EXPECT_NO_THROW(CheckSourceParams(input.sources));
  EXPECT_NO_THROW(CheckSpatialParams(input.spatial_params));
  EXPECT_NO_THROW(CheckSolverParams(input.solver_params));
}

// The tests below build structs directly, for values the YAML reader can not
// easily produce.

MaterialParams MakeMaterial(const std::string& name) {
  MaterialParams material;
  material.name = name;
  material.total_xs = {1.0};
  material.scatter_moments = {0.5};
  material.nu = {0.0};
  material.fission_xs = {0.0};
  material.chis = {0.0};
  return material;
}

TEST(InputChecks, NonFiniteCrossSectionsThrow) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();

  MaterialParams material = MakeMaterial("m");
  material.total_xs = {nan};
  EXPECT_THROW(CheckMaterialParams({material}), Error);
  material.total_xs = {inf};
  EXPECT_THROW(CheckMaterialParams({material}), Error);

  material = MakeMaterial("m");
  material.scatter_moments = {nan};
  EXPECT_THROW(CheckMaterialParams({material}), Error);
  material.scatter_moments = {inf};
  EXPECT_THROW(CheckMaterialParams({material}), Error);
}

TEST(InputChecks, InvalidFissionDataThrows) {
  for (const double value : {std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity(), -1.0}) {
    MaterialParams material = MakeMaterial("m");
    material.nu = {value};
    EXPECT_THROW(CheckMaterialParams({material}), Error) << "nu " << value;
    material = MakeMaterial("m");
    material.fission_xs = {value};
    EXPECT_THROW(CheckMaterialParams({material}), Error)
        << "fission_xs " << value;
    material = MakeMaterial("m");
    material.chis = {value};
    EXPECT_THROW(CheckMaterialParams({material}), Error) << "chi " << value;
  }
}

TEST(InputChecks, ZeroCrossSectionsAreAllowed) {
  MaterialParams material = MakeMaterial("void_like");
  material.total_xs = {0.0};
  material.scatter_moments = {0.0};
  EXPECT_NO_THROW(CheckMaterialParams({material}));
}

TEST(InputChecks, MaterialNeedsGroupsAndMoments) {
  MaterialParams material = MakeMaterial("m");
  material.total_xs.clear();
  EXPECT_THROW(CheckMaterialParams({material}), Error);

  material = MakeMaterial("m");
  material.scatter_moments.clear();
  EXPECT_THROW(CheckMaterialParams({material}), Error);
}

TEST(InputChecks, AtLeastOneMaterialIsRequired) {
  EXPECT_THROW(CheckMaterialParams({}), Error);
}

TEST(InputChecks, EmptyListsAreValidForOptionalBlocks) {
  EXPECT_NO_THROW(CheckBoundaryParams({}));
  EXPECT_NO_THROW(CheckSourceParams({}));
}

TEST(InputChecks, SourceNeedsAStrength) {
  SourceParams source;
  source.name = "s";
  EXPECT_THROW(CheckSourceParams({source}), Error);
  source.strengths = {1.0};
  EXPECT_NO_THROW(CheckSourceParams({source}));
}

TEST(InputChecks, NonFiniteSourceStrengthsThrow) {
  SourceParams source;
  source.name = "s";
  source.strengths = {std::numeric_limits<double>::quiet_NaN()};
  EXPECT_THROW(CheckSourceParams({source}), Error);
  source.strengths = {std::numeric_limits<double>::infinity()};
  EXPECT_THROW(CheckSourceParams({source}), Error);
}

TEST(InputChecks, SpatialOrderBoundary) {
  SpatialParams spatial;
  spatial.order = 0;
  EXPECT_THROW(CheckSpatialParams(spatial), Error);
  spatial.order = 1;
  EXPECT_NO_THROW(CheckSpatialParams(spatial));
  spatial.order = 2;
  EXPECT_NO_THROW(CheckSpatialParams(spatial));
}

TEST(InputChecks, NonFiniteToleranceThrows) {
  SolverParams solver;
  solver.source_iter_params.tolerance =
      std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(CheckSolverParams(solver), Error);
  solver.source_iter_params.tolerance = std::numeric_limits<double>::infinity();
  EXPECT_THROW(CheckSolverParams(solver), Error);
}

}  // namespace nekrt
