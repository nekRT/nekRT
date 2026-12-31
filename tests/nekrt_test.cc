// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

// End-to-end tests: each one runs the nekrt executable on a small problem and
// checks its exit code, its output, and the scalar flux that it exports.

#include <gtest/gtest.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <mfem.hpp>
#include <sstream>
#include <string>
#include <vector>

namespace nekrt {
namespace {

// One-group problem on the square [0, 2]^2. The left half (x < 1) is the
// region "left" and the right half is the region "right".
struct Problem {
  double source_strength = 3.0;
  int n_elements = 4;  // per side, even
  int order = 1;
  std::string total_xs = "1.0";
  std::string left_scatter_xs = "0.0";
  std::string left_nu = "0.0";
  std::string left_fission_xs = "0.0";
  std::string right_scatter_xs = "0.0";
  double tolerance = 1.0e-10;
  int max_iterations = 200;
  std::string boundary_type = "vacuum";
  std::string export_values = "scalar_flux";
  std::string mesh_filename;  // empty: use the generated mesh
};

struct RunResult {
  int exit_code = -1;
  std::string output;  // stdout and stderr
};

struct ScalarFlux {
  std::vector<double> points;  // x, y, z of each point
  std::vector<double> values;
};

std::string ReadFile(const std::filesystem::path& path) {
  std::ifstream file(path);
  std::stringstream text;
  text << file.rdbuf();
  return text.str();
}

std::vector<unsigned char> DecodeBase64(const std::string& text) {
  const std::string alphabet =
      "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  std::vector<unsigned char> bytes;
  std::uint32_t buffer = 0;
  int n_bits = 0;
  for (const char c : text) {
    const std::size_t value = alphabet.find(c);
    if (value == std::string::npos) continue;
    buffer = (buffer << 6) | static_cast<std::uint32_t>(value);
    n_bits += 6;
    if (n_bits >= 8) {
      n_bits -= 8;
      bytes.push_back(static_cast<unsigned char>((buffer >> n_bits) & 0xFF));
    }
  }
  return bytes;
}

// Reads the first Float64 DataArray after `marker` in an uncompressed VTU file:
// a base64 byte count padded to 8 characters, then the base64 data.
std::vector<double> ReadDataArray(const std::string& vtu,
                                  const std::string& marker) {
  std::size_t begin = vtu.find(marker);
  if (begin == std::string::npos) return {};
  begin = vtu.find("format=\"binary\"", begin);
  begin = vtu.find('\n', begin) + 1;
  const std::size_t end = vtu.find("</DataArray>", begin);
  const std::vector<unsigned char> bytes =
      DecodeBase64(vtu.substr(begin + 8, end - begin - 8));
  std::vector<double> values(bytes.size() / sizeof(double));
  std::memcpy(values.data(), bytes.data(), values.size() * sizeof(double));
  return values;
}

// The value printed after `label` in the run summary, or -1.
int SummaryCount(const std::string& output, const std::string& label) {
  const std::size_t pos = output.find(label + " | ");
  if (pos == std::string::npos) return -1;
  return std::stoi(output.substr(pos + label.size() + 3));
}

double MaxRelativeDifference(const std::vector<double>& a,
                             const std::vector<double>& b) {
  double difference = 0.0;
  for (std::size_t i = 0; i < a.size(); i++)
    difference = std::max(difference, std::abs(a[i] - b[i]) / std::abs(b[i]));
  return difference;
}

class NekrtTest : public testing::Test {
 protected:
  void SetUp() override {
    std::string name =
        testing::UnitTest::GetInstance()->current_test_info()->name();
    std::replace(name.begin(), name.end(), '/', '_');
    directory_ = std::filesystem::temp_directory_path() /
                 ("nekrt_" + name + "_" + std::to_string(getpid()));
    std::filesystem::create_directories(directory_);
  }

  void TearDown() override { std::filesystem::remove_all(directory_); }

  RunResult Run(const Problem& problem) {
    std::filesystem::remove_all(directory_ / "output");
    if (problem.mesh_filename.empty()) WriteMesh(problem.n_elements);
    WriteInput(problem);
    const std::filesystem::path log = directory_ / "log.txt";
    const std::string command = std::string("\"") + NEKRT_EXECUTABLE + "\" \"" +
                                (directory_ / "input.yaml").string() +
                                "\" > \"" + log.string() + "\" 2>&1";
    const int status = std::system(command.c_str());
    RunResult result;
    if (WIFEXITED(status)) result.exit_code = WEXITSTATUS(status);
    result.output = ReadFile(log);
    return result;
  }

  // The scalar flux exported by the last run.
  ScalarFlux ReadScalarFlux() const {
    ScalarFlux flux;
    const std::filesystem::path output = directory_ / "output";
    if (!std::filesystem::exists(output)) return flux;
    for (const auto& entry :
         std::filesystem::recursive_directory_iterator(output)) {
      if (entry.path().extension() != ".vtu") continue;
      const std::string vtu = ReadFile(entry.path());
      flux.points = ReadDataArray(vtu, "<Points>");
      flux.values = ReadDataArray(vtu, "Name=\"scalar_flux_g0\"");
    }
    return flux;
  }

 private:
  void WriteMesh(const int n_elements) const {
    mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
        n_elements, n_elements, mfem::Element::QUADRILATERAL, true, 2.0, 2.0);
    for (int e = 0; e < mesh.GetNE(); e++) {
      mfem::Vector center;
      mesh.GetElementCenter(e, center);
      mesh.SetAttribute(e, center[0] < 1.0 ? 1 : 2);
    }
    for (int b = 0; b < mesh.GetNBE(); b++) mesh.SetBdrAttribute(b, 1);
    mesh.SetAttributes();
    mesh.attribute_sets.SetAttributeSet("region:left_region",
                                        mfem::Array<int>({1}));
    mesh.attribute_sets.SetAttributeSet("region:right_region",
                                        mfem::Array<int>({2}));
    mesh.bdr_attribute_sets.SetAttributeSet("boundary:outer_wall",
                                            mfem::Array<int>({1}));
    mesh.Save((directory_ / "square.mesh").string(), 16);
  }

  void WriteInput(const Problem& problem) const {
    std::ofstream(directory_ / "input.yaml")
        << "version: 0\n"
        << "problem: { name: square, mode: fixed_source }\n"
        << "mesh: { filename: \""
        << (problem.mesh_filename.empty() ? "square.mesh"
                                          : problem.mesh_filename)
        << "\" }\n"
        << "boundary_conditions:\n"
        << "  - { name: outer_wall, type: " << problem.boundary_type << " }\n"
        << "materials:\n"
        << "  - { name: left, total_xs: [" << problem.total_xs
        << "], scatter_xs: [[[" << problem.left_scatter_xs << "]]], nu: ["
        << problem.left_nu << "], fission_xs: [" << problem.left_fission_xs
        << "], chi: [1.0] }\n"
        << "  - { name: right, total_xs: [" << problem.total_xs
        << "], scatter_xs: [[[" << problem.right_scatter_xs
        << "]]], nu: [0.0], fission_xs: [0.0], chi: [0.0] }\n"
        << "sources:\n"
        << "  - { name: uniform, type: volumetric, strength: ["
        << problem.source_strength << "] }\n"
        << "regions:\n"
        << "  - { name: left_region, material: left, source: uniform }\n"
        << "  - { name: right_region, material: right, source: uniform }\n"
        << "angular:\n"
        << "  type: tensor_product\n"
        << "  polar_quad_set: { type: gauss_legendre, n_directions: 2 }\n"
        << "  azimuthal_quad_set: { type: trapezoid, n_directions: 4 }\n"
        << "spatial: { node_placement: gauss_lobatto_legendre, order: "
        << problem.order << " }\n"
        << "solver:\n"
        << "  gmres_angular_flux_degree: 0\n"
        << "  source_iterations: { tolerance: " << problem.tolerance
        << ", max_iterations: " << problem.max_iterations << " }\n"
        << "output: { format: vtu, export_values: [" << problem.export_values
        << "] }\n";
  }

  std::filesystem::path directory_;
};

// ---------------------------------------------------------------------------
// Verification
// ---------------------------------------------------------------------------

class NekrtOrderTest : public NekrtTest,
                       public testing::WithParamInterface<int> {};

// In a pure absorber the angular flux a distance s along the ray from the
// boundary is Q / (4 pi Sigma_t) (1 - exp(-Sigma_t s)). The four azimuths point
// along +-x and +-y, and the two-point Gauss polar set has sin^2 = 2/3 and unit
// weights, so the discrete ordinates scalar flux is a sum over four smooth
// terms and only the spatial error is left. Continuous Galerkin without
// stabilization converges as h^(p+1) for odd p but only h^p for even p on
// uniform meshes.
TEST_P(NekrtOrderTest, AbsorberConvergesToAnalyticFlux) {
  Problem problem;
  problem.order = GetParam();
  problem.total_xs = "1.0";
  const double total_xs = 1.0;
  const double sin_polar = std::sqrt(2.0 / 3.0);

  std::vector<double> errors;
  for (const int n_elements : {4, 8}) {
    problem.n_elements = n_elements;
    const RunResult result = Run(problem);
    ASSERT_EQ(result.exit_code, 0) << result.output;
    const ScalarFlux flux = ReadScalarFlux();
    ASSERT_FALSE(flux.values.empty());
    ASSERT_EQ(flux.points.size(), 3 * flux.values.size());

    double sum_of_squares = 0.0;
    for (std::size_t i = 0; i < flux.values.size(); i++) {
      const double x = flux.points[3 * i];
      const double y = flux.points[3 * i + 1];
      double exact = 0.0;
      for (const double distance : {x, 2.0 - x, y, 2.0 - y})
        exact += problem.source_strength / (4.0 * total_xs) *
                 (1.0 - std::exp(-total_xs * distance / sin_polar));
      sum_of_squares += std::pow(flux.values[i] - exact, 2);
    }
    errors.push_back(std::sqrt(sum_of_squares / flux.values.size()));
  }
  const int expected_rate =
      problem.order % 2 == 1 ? problem.order + 1 : problem.order;
  const double rate = std::log2(errors[0] / errors[1]);
  EXPECT_GT(rate, expected_rate - 0.2) << errors[0] << " -> " << errors[1];
}

INSTANTIATE_TEST_SUITE_P(Orders, NekrtOrderTest, testing::Values(1, 2, 3));

// With one group and chi = 1, a fission source nu Sigma_f phi is the same as
// an isotropic scattering source with Sigma_s = nu Sigma_f. The flux must not
// depend on which loop converges it. Only the left half is fissile, so
// production that reaches the wrong elements shows up too.
TEST_F(NekrtTest, FissionMatchesEquivalentScattering) {
  Problem fission;
  fission.left_scatter_xs = "0.3";
  fission.left_nu = "2.0";
  fission.left_fission_xs = "0.2";
  fission.right_scatter_xs = "0.5";
  const RunResult fission_result = Run(fission);
  ASSERT_EQ(fission_result.exit_code, 0) << fission_result.output;
  const ScalarFlux fission_flux = ReadScalarFlux();

  Problem scattering = fission;
  scattering.left_scatter_xs = "0.7";
  scattering.left_nu = "0.0";
  scattering.left_fission_xs = "0.0";
  const RunResult scattering_result = Run(scattering);
  ASSERT_EQ(scattering_result.exit_code, 0) << scattering_result.output;
  const ScalarFlux scattering_flux = ReadScalarFlux();

  ASSERT_FALSE(fission_flux.values.empty());
  ASSERT_EQ(fission_flux.values.size(), scattering_flux.values.size());
  EXPECT_LT(MaxRelativeDifference(fission_flux.values, scattering_flux.values),
            1.0e-8);
}

// The transport equation is linear, so the flux scales with the source. A
// convergence test with an absolute tolerance breaks this for weak sources.
TEST_F(NekrtTest, FluxScalesWithSourceStrength) {
  Problem problem;
  problem.left_scatter_xs = "0.5";
  problem.right_scatter_xs = "0.5";
  problem.source_strength = 1.0;
  const RunResult reference_result = Run(problem);
  ASSERT_EQ(reference_result.exit_code, 0) << reference_result.output;
  const ScalarFlux reference = ReadScalarFlux();
  ASSERT_FALSE(reference.values.empty());

  for (const double strength : {1.0e-12, 1.0e12}) {
    problem.source_strength = strength;
    const RunResult result = Run(problem);
    ASSERT_EQ(result.exit_code, 0) << result.output;
    ScalarFlux scaled = ReadScalarFlux();
    ASSERT_EQ(scaled.values.size(), reference.values.size());
    for (double& value : scaled.values) value /= strength;
    EXPECT_LT(MaxRelativeDifference(scaled.values, reference.values), 1.0e-6)
        << "strength " << strength;
  }
}

// The solution must not depend on what the memory held before the run. glibc
// fills new allocations with the complement of MALLOC_PERTURB_, which turns a
// vector that is read before it is set into huge values. Other C libraries
// ignore the variable.
TEST_F(NekrtTest, FluxDoesNotDependOnUninitializedMemory) {
  const Problem absorber;
  setenv("MALLOC_PERTURB_", "1", /*overwrite=*/1);
  const RunResult perturbed = Run(absorber);
  unsetenv("MALLOC_PERTURB_");
  EXPECT_EQ(perturbed.exit_code, 0) << perturbed.output;
}

// ---------------------------------------------------------------------------
// Iteration limits
// ---------------------------------------------------------------------------

// A run that needs N iterations must pass with max_iterations = N and fail
// with N - 1.
TEST_F(NekrtTest, ScatterIterationLimitIsExact) {
  Problem problem;
  problem.left_scatter_xs = "0.5";
  problem.right_scatter_xs = "0.5";
  problem.tolerance = 1.0e-6;
  const RunResult converged = Run(problem);
  ASSERT_EQ(converged.exit_code, 0) << converged.output;
  const int n_iterations = SummaryCount(converged.output, "Scatter Iter.");
  ASSERT_GT(n_iterations, 1);

  problem.max_iterations = n_iterations;
  EXPECT_EQ(Run(problem).exit_code, 0);

  problem.max_iterations = n_iterations - 1;
  const RunResult stopped = Run(problem);
  EXPECT_EQ(stopped.exit_code, 1);
  EXPECT_NE(stopped.output.find("Source iterations did not converge"),
            std::string::npos)
      << stopped.output;
}

TEST_F(NekrtTest, FissionIterationLimitIsExact) {
  Problem problem;
  problem.left_nu = "2.0";
  problem.left_fission_xs = "0.25";
  problem.tolerance = 1.0e-6;
  const RunResult converged = Run(problem);
  ASSERT_EQ(converged.exit_code, 0) << converged.output;
  const int n_iterations = SummaryCount(converged.output, "Outer Iter.");
  // Two passes would mean that the fission source never changed the flux.
  ASSERT_GT(n_iterations, 2);

  problem.max_iterations = n_iterations;
  EXPECT_EQ(Run(problem).exit_code, 0);

  problem.max_iterations = n_iterations - 1;
  const RunResult stopped = Run(problem);
  EXPECT_EQ(stopped.exit_code, 1);
  EXPECT_NE(stopped.output.find("Fission source did not converge"),
            std::string::npos)
      << stopped.output;
}

// A supercritical problem with a fixed source has no steady state. It must
// stop with an error instead of running forever or reporting a flux.
TEST_F(NekrtTest, SupercriticalProblemStopsWithAnError) {
  Problem problem;
  problem.left_nu = "2.5";
  problem.left_fission_xs = "4.0";
  problem.total_xs = "4.0";
  problem.max_iterations = 30;
  const RunResult result = Run(problem);
  EXPECT_EQ(result.exit_code, 1);
  EXPECT_NE(result.output.find("Fission source did not converge"),
            std::string::npos)
      << result.output;
  EXPECT_TRUE(ReadScalarFlux().values.empty());
}

// ---------------------------------------------------------------------------
// Robustness
// ---------------------------------------------------------------------------

// 561 unknowns per ordinate: small for a real problem, but enough for GMRES
// to stagnate if it is restarted too early or has no preconditioner.
TEST_F(NekrtTest, LinearSolveConvergesOnTheTwoSquaresMesh) {
  Problem problem;
  problem.mesh_filename = std::string(TEST_DIR) + "/mesh/two_squares.msh";
  problem.order = 2;
  const RunResult result = Run(problem);
  EXPECT_EQ(result.exit_code, 0) << result.output;
}

TEST_F(NekrtTest, UnsupportedFeaturesStopWithAnError) {
  Problem reflective;
  reflective.boundary_type = "reflective";
  const RunResult boundary = Run(reflective);
  EXPECT_EQ(boundary.exit_code, 1);
  EXPECT_NE(boundary.output.find("Reflective boundaries are not supported"),
            std::string::npos)
      << boundary.output;

  Problem angular_flux;
  angular_flux.export_values = "angular_flux";
  const RunResult exported = Run(angular_flux);
  EXPECT_EQ(exported.exit_code, 1);
  EXPECT_NE(exported.output.find("angular_flux export is not supported"),
            std::string::npos)
      << exported.output;
}

}  // namespace
}  // namespace nekrt
