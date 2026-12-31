// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include <fmt/core.h>
#include <fmt/format.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <format>
#include <iostream>
#include <limits>
#include <memory>
#include <mfem.hpp>
#include <string>
#include <vector>

#include "bcs/boundary.h"
#include "materials/material.h"
#include "materials/material_bank.h"
#include "math/real_spherical_harmonics.h"
#include "physics.h"
#include "quadrature/quadrature.h"
#include "regions/region.h"
#include "simulation/simulation_monitor.h"
#include "sources/source.h"
#include "spatial/spectral_element_space.h"
#include "utils/constants.h"
#include "utils/enums.h"
#include "utils/errors.h"
#include "utils/input_parameters.h"
#include "utils/output.h"

using namespace mfem;

namespace {

// Wall seconds between two steady_clock time points.
double Seconds(const std::chrono::steady_clock::time_point start,
               const std::chrono::steady_clock::time_point end) {
  return std::chrono::duration<double>(end - start).count();
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " <input_file_name>\n";
    return 1;
  }

  const auto run_start = std::chrono::steady_clock::now();
  nekrt::PrintHeader();

  const std::string input_filename = argv[1];
  try {
    const nekrt::InputParameters input_params =
        nekrt::ReadInputFile(input_filename);

    nekrt::PrintProblem(input_filename, input_params);

    // Build the problem data. Each vector is in input order, so the index of
    // an entry is its ID.
    const std::vector<nekrt::Boundary> boundaries =
        nekrt::BuildBoundaries(input_params.boundaries);
    nekrt::MaterialBank material_bank(input_params.materials);
    const std::vector<nekrt::Source> independent_sources =
        nekrt::BuildSources(input_params.sources);
    const std::vector<nekrt::Region> regions = nekrt::BuildRegions(
        input_params.regions, nekrt::CreateNameIndexMap(input_params.materials),
        nekrt::CreateNameIndexMap(input_params.sources));

    const int n_groups = material_bank.n_groups();

    // MFEM aborts instead of throwing when the mesh file is missing.
    const std::string& mesh_filename = input_params.mesh_params.filename;
    nekrt::NekRTError(!std::filesystem::exists(mesh_filename),
                      "Mesh file '" + mesh_filename + "' not found.");
    Mesh mesh(mesh_filename);

    // Map each element to its region and each boundary element to its
    // boundary condition.
    const Array<int> element_regions = nekrt::CreateElementRegions(
        nekrt::CreateNameIndexMap(input_params.regions), mesh);
    const Array<int> element_materials =
        nekrt::CreateElementMaterials(element_regions, regions);
    const Array<int> element_ind_sources =
        nekrt::CreateElementSources(element_regions, regions);
    const Array<int> element_boundaries = nekrt::CreateElementBoundaries(
        nekrt::CreateNameIndexMap(input_params.boundaries), mesh);

    // create spherical quadrature set
    nekrt::QuadSet2D angular_quad_set =
        nekrt::SphericalQuadSet(input_params.angular_params);

    // The eigenvalue columns are for an eigenvalue run mode, which RunMode
    // does not have yet.
    nekrt::PrintSourceIterationColumns(/*include_eigenvalue=*/false);

    nekrt::SpectralElementSpace se_space(mesh, input_params.spatial_params);

    // The scattering source degree is set by the supplied Legendre moments.
    const int scatter_source_degree = material_bank.scatter_source_degree();

    // Create spherical harmonics
    int highest_degree =
        std::max(scatter_source_degree,
                 input_params.solver_params.gmres_angular_flux_degree);
    nekrt::RealSphericalHarmonics spherical_harmonics(angular_quad_set,
                                                      highest_degree);

    // Create source moments
    int n_source_moments = scatter_source_degree + 1;
    n_source_moments *= n_source_moments;
    Array<int> source_offsets(n_groups * n_source_moments + 1);
    for (auto i = 0; i < source_offsets.Size(); i++) {
      source_offsets[i] = i * se_space.l2_space().GetVSize();
    }
    BlockVector old_source_moments(source_offsets);
    BlockVector new_source_moments(source_offsets);

    new_source_moments = 0.0;

    // Create angular flux moments
    int n_flux_moments =
        input_params.solver_params.gmres_angular_flux_degree + 1;
    n_flux_moments *= n_flux_moments;
    Array<int> angular_flux_offsets(n_groups * n_flux_moments + 1);
    for (auto i = 0; i < angular_flux_offsets.Size(); i++)
      angular_flux_offsets[i] = i * se_space.h1_space().GetVSize();

    BlockVector old_angular_flux_moments(angular_flux_offsets);
    BlockVector outer_angular_flux_moments(angular_flux_offsets);
    BlockVector new_angular_flux_moments(angular_flux_offsets);

    new_angular_flux_moments = 0.0;

    // initialize zeroth flux moments to 1.0 for k-eigenvalue simulations
    if (input_params.problem_params.run_mode == nekrt::RunMode::KEigenvalue) {
      for (auto g = 0; g < n_groups; g++)
        new_angular_flux_moments.GetBlock(g * n_flux_moments) = 1.0;
    }

    // precompute independent sources
    mfem::Array<int> ind_source_offsets(n_groups + 1);
    for (auto i = 0; i < n_groups + 1; i++) {
      ind_source_offsets[i] = i * se_space.l2_space().GetVSize();
    }
    mfem::BlockVector ind_sources(ind_source_offsets);
    nekrt::ConstructIndependentSource(n_groups, element_ind_sources,
                                      independent_sources, ind_sources);

    // preallocate solution, source vectors
    mfem::Vector total_source(se_space.l2_space().GetVSize());
    mfem::Vector fission_source(se_space.l2_space().GetVSize());
    mfem::Vector fission_production(se_space.l2_space().GetVSize());
    mfem::Vector scatter_source(se_space.l2_space().GetVSize());
    mfem::Vector ind_source;  // this will just be a reference later, so no need
                              // to allocate memory

    mfem::Vector psi(
        se_space.h1_space().GetVSize());  // H1 (continuous) flux vector
    mfem::Vector psi_e(se_space.l2_space().GetVSize());  // L2-space flux vector
    mfem::Vector phi00(se_space.l2_space().GetVSize());

    total_source = 0.0;
    fission_source = 0.0;
    fission_production = 0.0;
    scatter_source = 0.0;
    psi = 0.0;
    phi00 = 0.0;

    // Associate the total source vector with the finite element space
    GridFunction total_source_gf(&se_space.l2_space(), total_source.GetData());
    GridFunctionCoefficient total_source_coeff(&total_source_gf);

    // Only vacuum boundaries are supported. Their inflow is zero, so they only
    // add the outflow term to the transport operator.
    for (const nekrt::Boundary& boundary : boundaries) {
      nekrt::NekRTError(boundary.type == nekrt::BoundaryType::Reflective,
                        "Reflective boundaries are not supported yet.");
    }
    Array<int> vacuum_bdr = nekrt::CreateBoundaryMarker(
        mesh, element_boundaries, boundaries, nekrt::BoundaryType::Vacuum);

    // The angular flux is not stored, so only the scalar flux can be exported.
    for (const nekrt::ExportValues value :
         input_params.output_params.export_values) {
      nekrt::NekRTError(
          value == nekrt::ExportValues::AngularFlux,
          "angular_flux export is not supported; use scalar_flux.");
    }

    // preallocate GMRES solver
    mfem::GMRESSolver gmres;
    gmres.SetRelTol(1e-8);
    gmres.SetAbsTol(1e-12);
    gmres.SetMaxIter(1000);
    gmres.SetKDim(50);

    nekrt::SimulationMonitor simulation_monitor;

    // Begin source iterations

    nekrt::NekRTError(
        input_params.problem_params.run_mode == nekrt::RunMode::KEigenvalue,
        "k-eigenvalue runs are not supported yet.");

    // Without fission there is nothing for the outer iterations to converge.
    const bool has_fission =
        std::ranges::any_of(material_bank.materials(), nekrt::IsFissile);

    const double source_iter_tol =
        input_params.solver_params.source_iter_params.tolerance;
    const unsigned int max_iterations =
        input_params.solver_params.source_iter_params.max_iterations;

    nekrt::RunSummary summary;
    summary.run_mode = input_params.problem_params.run_mode;
    summary.tolerance = source_iter_tol;

    const auto iteration_start = std::chrono::steady_clock::now();

    while (simulation_monitor.fission_source_error > source_iter_tol) {
      outer_angular_flux_moments = new_angular_flux_moments;
      simulation_monitor.scatter_source_error =
          std::numeric_limits<double>::infinity();
      unsigned int iteration = 0;

      while (simulation_monitor.scatter_source_error > source_iter_tol) {
        // Copy, not Swap: BlockVector does not override Vector::Swap, so a
        // swap leaves each vector's GetBlock() views on the other's data.
        old_source_moments = new_source_moments;
        old_angular_flux_moments = new_angular_flux_moments;

        new_source_moments = 0.0;
        new_angular_flux_moments = 0.0;

        for (auto g = 0; g < n_groups; g++) {
          ind_source.MakeRef(ind_sources.GetBlock(g), 0,
                             ind_sources.BlockSize(g));
          PWConstCoefficient total_xs_coeff(nekrt::GetTotalXSByAttribute(
              mesh, element_regions, regions, material_bank, g));
          nekrt::ConstructFissionSource(
              fission_production, g, simulation_monitor.k_eff,
              element_materials, material_bank, fission_source);
          for (auto n = 0; n < angular_quad_set.n_nodes; n++) {
            nekrt::ConstructScatterSource(
                scatter_source, old_source_moments, spherical_harmonics, g, n,
                material_bank.scatter_source_degree());

            total_source = 0.0;
            total_source.Add(1.0, scatter_source);
            total_source.Add(1.0, fission_source);
            total_source.Add(1.0, ind_source);

            const double azim_angle =
                nekrt::GetAzimuthValue(n, angular_quad_set);
            const double polar_cosine =
                nekrt::GetPolarCosineValue(n, angular_quad_set);
            mfem::Vector ordinate_cartesian =
                nekrt::PolarToRectangular(azim_angle, std::acos(polar_cosine));
            ordinate_cartesian.SetSize(mesh.Dimension());
            VectorConstantCoefficient ordinate(ordinate_cartesian);

            BilinearForm A(&se_space.h1_space());
            A.AddDomainIntegrator(
                new MassIntegrator(total_xs_coeff, &se_space.volume_rule()));
            A.AddDomainIntegrator(
                new ConservativeConvectionIntegrator(ordinate, 1.0));
            // On a boundary face this adds max(Omega . n, 0) psi v: the outflow
            // term of the weak form. Vacuum inflow is zero.
            A.AddBdrFaceIntegrator(new DGTraceIntegrator(ordinate, 1.0, 0.5),
                                   vacuum_bdr);
            A.Assemble(0);
            A.Finalize(0);

            LinearForm rhs(&se_space.h1_space());
            rhs.AddDomainIntegrator(new DomainLFIntegrator(
                total_source_coeff, &se_space.volume_rule()));
            rhs.Assemble();

            // TO-DO: psi should be initialized using the angular flux spherical
            // harmonic expansion
            psi = 0.0;

            gmres.SetOperator(A.SpMat());
            gmres.Mult(rhs, psi);

            nekrt::NekRTError(
                !gmres.GetConverged(),
                "GMRES did not converge. \nFinal residual norm: " +
                    std::format("{:.4e}", gmres.GetFinalNorm()) +
                    "\nFinal relative residual norm: " +
                    std::format("{:.4e}", gmres.GetFinalRelNorm()));
            summary.transport_solves++;
            summary.gmres_iterations += gmres.GetNumIterations();
            summary.max_gmres_iterations = std::max(
                summary.max_gmres_iterations, gmres.GetNumIterations());

            nekrt::UpdateFluxMoments(
                new_angular_flux_moments, n, g, spherical_harmonics,
                angular_quad_set, psi,
                input_params.solver_params.gmres_angular_flux_degree);
            se_space.element_restriction()->Mult(psi, psi_e);
            nekrt::UpdateScatterMoments(
                new_source_moments, n, g, spherical_harmonics, angular_quad_set,
                psi_e, material_bank.scatter_source_degree(), element_materials,
                material_bank);
          }
        }
        iteration++;
        summary.scatter_iterations++;
        const double q_change =
            new_source_moments.DistanceTo(old_source_moments);
        const double q_norm = new_source_moments.Norml2();
        // No scattering anywhere means q is zero and already converged.
        simulation_monitor.scatter_source_error =
            q_norm > 0.0 ? q_change / q_norm : 0.0;
        nekrt::PrintSourceIterationRow(nekrt::ScatterIterationRow{
            iteration, q_change, simulation_monitor.scatter_source_error});
        nekrt::NekRTError(
            iteration >= max_iterations &&
                simulation_monitor.scatter_source_error > source_iter_tol,
            "Source iterations did not converge in max_iterations.");
      }

      summary.outer_iterations++;
      summary.max_scatter_iterations =
          std::max(summary.max_scatter_iterations, iteration);
      summary.scatter_error = simulation_monitor.scatter_source_error;

      if (!has_fission) break;

      // The fission source uses the outer flux, so the outer iterations have
      // converged once the flux stops changing between them.
      const double phi_norm = new_angular_flux_moments.Norml2();

      simulation_monitor.fission_source_error =
          phi_norm > 0.0 ? new_angular_flux_moments.DistanceTo(
                               outer_angular_flux_moments) /
                               phi_norm
                         : 0.0;
      summary.has_outer_error = true;
      summary.outer_error = simulation_monitor.fission_source_error;
      nekrt::NekRTError(
          summary.outer_iterations >= max_iterations &&
              simulation_monitor.fission_source_error > source_iter_tol,
          "Fission source did not converge in max_iterations.");
      nekrt::ConstructFissionProduction(
          new_angular_flux_moments, *se_space.element_restriction(),
          n_flux_moments, element_materials, material_bank, phi00,
          fission_production);
    }

    // Write the scalar flux of each group, phi^g = sqrt(4 pi) phi^g_00.
    const auto output_start = std::chrono::steady_clock::now();
    const std::string& problem_name = input_params.problem_params.name;
    const std::filesystem::path output_prefix =
        std::filesystem::path(input_filename).parent_path() / "output";
    ParaViewDataCollection paraview(problem_name, &mesh);
    paraview.SetPrefixPath(output_prefix.string());
    paraview.SetLevelsOfDetail(input_params.spatial_params.order);
    paraview.SetHighOrderOutput(true);
    paraview.SetDataFormat(VTKFormat::BINARY);

    nekrt::ExportInfo export_info;
    export_info.format = input_params.output_params.output_format;
    export_info.directory = (output_prefix / problem_name).string();

    // The grid functions must outlive Save().
    std::vector<std::unique_ptr<GridFunction>> scalar_flux;
    for (auto g = 0; g < n_groups; g++) {
      Vector& phi00_g = new_angular_flux_moments.GetBlock(g * n_flux_moments);
      // Scaled in place: the moments are not used again.
      phi00_g *= std::sqrt(nekrt::kFourPi);
      scalar_flux.push_back(std::make_unique<GridFunction>(&se_space.h1_space(),
                                                           phi00_g.GetData()));
      export_info.fields.push_back(fmt::format("scalar_flux_g{}", g));
      paraview.RegisterField(export_info.fields.back(),
                             scalar_flux.back().get());
    }
    nekrt::PrintExport(export_info);
    paraview.SetCycle(0);
    paraview.SetTime(0.0);
    paraview.Save();
    nekrt::NekRTError(paraview.Error() != DataCollection::NO_ERROR,
                      "Failed to write VTU output.");
    fmt::print(
        "{}\n",
        nekrt::FormatField(
            "Wrote",
            (output_prefix / problem_name / (problem_name + ".pvd")).string()));

    const auto run_end = std::chrono::steady_clock::now();
    summary.setup_time = Seconds(run_start, iteration_start);
    summary.iteration_time = Seconds(iteration_start, output_start);
    summary.output_time = Seconds(output_start, run_end);
    summary.total_time = Seconds(run_start, run_end);
    nekrt::PrintRunSummary(summary);

  } catch (const nekrt::Error& e) {
    std::cerr << "Error: " << e.what() << '\n';
    return 1;
  }

  return 0;
}
