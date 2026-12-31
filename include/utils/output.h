// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#ifndef NEKRT_UTILS_OUTPUT_H_
#define NEKRT_UTILS_OUTPUT_H_

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

#include "utils/enums.h"
#include "utils/input_parameters.h"

namespace nekrt {

/// Width of the right-aligned label column in `Label | value` lines.
inline constexpr int kLabelWidth = 16;

/// Maximum width of a line of nekRT output.
inline constexpr int kLineWidth = 80;

/// Information about the current run, printed in the header.
struct RunInfo {
  std::string date_time;  ///< Local start time, `YYYY-MM-DD HH:MM:SS`.
  std::string hostname;   ///< Host the run is on.
};

/**
 * @brief Collect the start time and hostname of the current run.
 *
 * @return Run information. A field that can't be determined is "unknown".
 */
RunInfo GetRunInfo();

/**
 * @brief Format one `Label | value` line with a right-aligned label.
 *
 * @param label Label, right-aligned to kLabelWidth. May be empty.
 * @param value Value printed after the separator.
 * @return Formatted line, ending in a newline.
 */
std::string FormatField(std::string_view label, std::string_view value);

/**
 * @brief Format a section banner, e.g. ` ====>  MESH  <====`, kLineWidth wide.
 *
 * @param title Section title.
 * @return Formatted banner, ending in a newline.
 */
std::string FormatBanner(std::string_view title);

/**
 * @brief Format the startup header: logo, wordmark, and build and run info.
 *
 * @param run_info Information about the current run.
 * @return Formatted header.
 */
std::string FormatHeader(const RunInfo& run_info);

/**
 * @brief Format the problem section: problem name, input file, and mesh file.
 *
 * @param input Path to the input file.
 * @param input_params Parameters read from the input file.
 * @return Formatted section.
 */
std::string FormatProblem(std::string_view input,
                          const InputParameters& input_params);

/**
 * @brief Format the mesh section.
 *
 * @param n_nodes Number of nodes in mesh
 * @param n_elements Number of elements in mesh
 * @param dimension Mesh dimension
 * @return Formatted section.
 */
std::string FormatMeshInfo(std::size_t n_nodes, std::size_t n_elements,
                           unsigned int dimension);

/**
 * @brief Print the startup header (see FormatHeader()) for the current run.
 *
 */
void PrintHeader();

/**
 * @brief Print the problem section (see FormatProblem()).
 *
 * @param input Path to the input file.
 * @param input_params Parameters read from the input file.
 */
void PrintProblem(std::string_view input, const InputParameters& input_params);

/**
 * @brief Print the mesh section (see FormatMeshInfo()).
 *
 * @param n_nodes Number of nodes in mesh
 * @param n_elements Number of elements in mesh
 * @param dimension Mesh dimension
 */
void PrintMeshInfo(std::size_t n_nodes, std::size_t n_elements,
                   unsigned int dimension);

/// One scattering (inner) iteration, printed as a source iteration table row.
struct ScatterIterationRow {
  unsigned int iteration = 0;   ///< Scattering iteration number.
  double source_change = 0.0;   ///< Change in scalar flux since last iteration.
  double relative_error = 0.0;  ///< flux_error relative to the scalar flux.
};

/// One power (outer) iteration, printed in the eigenvalue columns of a row.
struct EigenvalueIterationRow {
  unsigned int iteration = 0;  ///< Power iteration number.
  double k_eff = 0.0;          ///< Current estimate of k-eff.
  double k_eff_error = 0.0;    ///< Change in k-eff since last iteration.
};

/**
 * @brief Format the source iteration section banner and table column headings.
 *
 * The scattering columns are always shown. The eigenvalue (power iteration)
 * columns are shown to their left when `include_eigenvalue` is true. With
 * both, every line is kLineWidth wide.
 *
 * @param include_eigenvalue Whether to include the eigenvalue columns.
 * @return Formatted banner and headings.
 */
std::string FormatSourceIterationColumns(bool include_eigenvalue);

/**
 * @brief Format a row of the fixed-source iteration table, aligned with
 * FormatSourceIterationColumns(false).
 *
 * @param scatter Scattering iteration to print.
 * @return Formatted row, ending in a newline.
 */
std::string FormatSourceIterationRow(const ScatterIterationRow& scatter);

/**
 * @brief Format a row of the eigenvalue iteration table, aligned with
 * FormatSourceIterationColumns(true).
 *
 * @param eigenvalue Power iteration to print.
 * @param scatter Scattering iteration to print.
 * @return Formatted row, ending in a newline.
 */
std::string FormatSourceIterationRow(const EigenvalueIterationRow& eigenvalue,
                                     const ScatterIterationRow& scatter);

/**
 * @brief Print the source iteration banner and table column headings (see
 * FormatSourceIterationColumns()).
 *
 * @param include_eigenvalue Whether to include the eigenvalue columns.
 */
void PrintSourceIterationColumns(bool include_eigenvalue);

/**
 * @brief Print a row of the fixed-source iteration table.
 *
 * @param scatter Scattering iteration to print.
 */
void PrintSourceIterationRow(const ScatterIterationRow& scatter);

/**
 * @brief Print a row of the eigenvalue iteration table.
 *
 * @param eigenvalue Power iteration to print.
 * @param scatter Scattering iteration to print.
 */
void PrintSourceIterationRow(const EigenvalueIterationRow& eigenvalue,
                             const ScatterIterationRow& scatter);

/// What the solver writes at the end of a run.
struct ExportInfo {
  OutputFormat format = OutputFormat::VTU;  ///< Output file format.
  std::string directory;            ///< Directory of the data collection.
  std::vector<std::string> fields;  ///< Names of the exported fields.
};

/**
 * @brief Format the export section: output format, directory, and fields.
 *
 * @param export_info What is written and where.
 * @return Formatted section. It ends after the last field, so that a line
 *   reporting the written file can follow it.
 */
std::string FormatExport(const ExportInfo& export_info);

/**
 * @brief Print the export section (see FormatExport()).
 *
 * @param export_info What is written and where.
 */
void PrintExport(const ExportInfo& export_info);

/// Statistics of a finished run, printed in the run summary section.
struct RunSummary {
  RunMode run_mode = RunMode::FixedSource;  ///< Problem type.
  unsigned int outer_iterations = 0;        ///< Outer (power) passes.
  unsigned int scatter_iterations = 0;  ///< Scattering iterations, all passes.
  unsigned int max_scatter_iterations = 0;  ///< Most in one outer pass.
  double tolerance = 0.0;                   ///< Source iteration tolerance.
  double scatter_error = 0.0;               ///< Last scattering relative error.
  bool has_outer_error = false;      ///< False when no material fissions.
  double outer_error = 0.0;          ///< Last outer relative error.
  std::size_t transport_solves = 0;  ///< Solves, group x ordinate x sweep.
  std::size_t gmres_iterations = 0;  ///< GMRES iterations over all solves.
  int max_gmres_iterations = 0;      ///< Most GMRES iterations in one solve.
  double setup_time = 0.0;           ///< Wall seconds from start to iteration.
  double iteration_time = 0.0;       ///< Wall seconds in source iteration.
  double output_time = 0.0;          ///< Wall seconds writing output.
  double total_time = 0.0;           ///< Wall seconds for the whole run.
};

/**
 * @brief Format the run summary section: iteration counts, final errors,
 * solver work, and wall times.
 *
 * @param summary Statistics of the finished run.
 * @return Formatted section.
 */
std::string FormatRunSummary(const RunSummary& summary);

/**
 * @brief Print the run summary section (see FormatRunSummary()).
 *
 * @param summary Statistics of the finished run.
 */
void PrintRunSummary(const RunSummary& summary);

}  // namespace nekrt

#endif  // NEKRT_UTILS_OUTPUT_H_
