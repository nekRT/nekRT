// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, nekRT

#include <fmt/core.h>

#include <filesystem>
#include <iostream>
#include <memory>
#include <mfem.hpp>
#include <string>
#include <unordered_map>
#include <vector>

#include "bcs/boundary.h"
#include "materials/material.h"
#include "materials/material_bank.h"
#include "math/legendre_polynomials.h"
#include "math/real_spherical_harmonics.h"
#include "physics.h"
#include "quadrature/quadrature.h"
#include "regions/region.h"
#include "simulation/simulation_monitor.h"
#include "sources/source.h"
#include "spatial/spectral_element_space.h"
#include "utils/enums.h"
#include "utils/errors.h"
#include "utils/input_parameters.h"
#include "utils/output.h"

using namespace mfem;

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " <input_file_name>\n";
    return 1;
  }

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

    // Create angular flux moments
    const int flux_moments_per_group =
        input_params.solver_params.gmres_angular_flux_degree + 1;
    int n_flux_moments =
        input_params.solver_params.gmres_angular_flux_degree + 1;
    n_flux_moments *= n_flux_moments;
    Array<int> angular_flux_offsets(n_groups * flux_moments_per_group);
    for (auto i = 0; i < angular_flux_offsets.Size(); i++)
      angular_flux_offsets[i] = i * se_space.h1_space().GetVSize();

    BlockVector old_angular_flux_moments(angular_flux_offsets);
    BlockVector outer_angular_flux_moments(angular_flux_offsets);
    BlockVector new_angular_flux_moments(angular_flux_offsets);

    // initialize zeroth flux moments to 1.0 for k-eigenvalue simulations
    if (input_params.problem_params.run_mode == nekrt::RunMode::KEigenvalue) {
      for (auto g = 0; g < n_groups; g++)
        new_angular_flux_moments.GetBlock(g * n_groups) = 1.0;
    }

    // preallocate solution, source vectors
    mfem::Vector total_source(se_space.l2_space().GetVSize());
    mfem::Vector fission_source(se_space.l2_space().GetVSize());
    mfem::Vector ind_source(se_space.l2_space().GetVSize());
    mfem::Vector scatter_source(se_space.l2_space().GetVSize());

    mfem::Vector psi(se_space.l2_space().GetVSize());
    mfem::Vector phi00(se_space.l2_space().GetVSize());

    total_source = 0.0;
    fission_source = 0.0;
    ind_source = 0.0;
    scatter_source = 0.0;
    psi = 0.0;
    phi00 = 0.0;

    // get boundary dofs
    Array<int> boundary_dofs;
    se_space.h1_space().GetBoundaryTrueDofs(boundary_dofs);

    // preallocate GMRES solver
    mfem::GMRESSolver gmres;

    nekrt::SimulationMonitor simulation_monitor;

    // Begin source iterations

    const double source_iter_tol =
        input_params.solver_params.source_iter_params.tolerance;

    while (simulation_monitor.fission_source_error > source_iter_tol) {
      outer_angular_flux_moments = new_angular_flux_moments;

      while (simulation_monitor.scatter_source_error > source_iter_tol) {
        old_source_moments.Swap(new_source_moments);
        old_angular_flux_moments.Swap(new_angular_flux_moments);

        new_source_moments = 0.0;
        new_angular_flux_moments = 0.0;

        for (auto g = 0; g < n_groups; g++) {
          nekrt::ConstructFissionSource(
              old_angular_flux_moments, *se_space.element_restriction(), g,
              simulation_monitor.k_eff, flux_moments_per_group,
              element_materials, material_bank, phi00, fission_source);
          for (auto n = 0; n < angular_quad_set.n_nodes; n++) {
            fmt::print("n = {}\n", n);

            nekrt::ConstructScatterSource(
                scatter_source, old_source_moments, spherical_harmonics, g, n,
                material_bank.scatter_source_degree());

            double quadrature_weight = angular_quad_set.weights[n];
            mfem::Vector ordinate_cartesian = nekrt::PolarToRectangular(
                angular_quad_set.first_axis_nodes[n],
                std::acos(angular_quad_set.second_axis_nodes[n]));
            VectorConstantCoefficient ordinate(ordinate_cartesian);

            PWConstCoefficient Sigma_t(nekrt::GetTotalXSFromRegions(
                element_regions, regions, material_bank.materials(), g));

            BilinearForm A(&se_space.h1_space());
            A.AddDomainIntegrator(
                new MassIntegrator(Sigma_t, &se_space.volume_rule()));
            A.AddDomainIntegrator(
                new ConservativeConvectionIntegrator(ordinate, 1.0));
            A.Assemble(0);
            A.Finalize(0);

            // GridFunctionCoefficient source_grid_function(&source);
            LinearForm rhs(&se_space.h1_space());
            // rhs.AddDomainIntegrator(new DomainLFIntegrator(
            //     source_grid_function, &se_space.volume_rule()));
            rhs.Assemble();

            // TO-DO: psi should be initialized using the angular flux spherical
            // harmonic expansion
            psi = 0.0;

            gmres.SetOperator(A);
            gmres.Mult(rhs, psi);

            nekrt::UpdateFluxMoments(new_angular_flux_moments, n, g,
                                     spherical_harmonics, angular_quad_set, psi,
                                     n_flux_moments - 1);
            nekrt::UpdateScatterMoments(
                new_source_moments, n, g, spherical_harmonics, angular_quad_set,
                psi, material_bank.scatter_source_degree(), element_materials,
                material_bank);
          }
        }
      }
    }

  } catch (const nekrt::Error& e) {
    std::cerr << "Error: " << e.what() << '\n';
    return 1;
  }

  return 0;
}
