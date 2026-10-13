// Stage-1 instrumentation driver for the *full* PISM ice-sheet model
// (the Stage-3 target).
//
// This driver chains all of PISM's process components together in the exact
// order of IceModel::step() (src/icemodel/IceModel.cc), using the public
// component APIs (the driver does not instantiate IceModel itself):
//
//   1. combine_basal_melt_rate          (grounded energy-model melt + ocean
//                                        shelf-base melt, ice-equivalent m/s)
//   2. stress balance update            (SSA + SIA, "ssa+sia"; 3-D velocity,
//                                        strain heating, basal frictional
//                                        heating; SSAFD Picard iteration
//                                        history is recorded per step)
//   3. max_timestep                     (submodel restrictions + "max" +
//                                        "end of the run" + 2-D CFL +
//                                        diffusivity; replica of
//                                        IceModel::max_timestep())
//   4. basal yield stress update        (Mohr-Coulomb plastic till)
//   5. age update                       (AgeModel, 3-D CFL-limited)
//   6. energy step                      (bedrock thermal unit + enthalpy
//                                        model)
//   7. mass continuity                  (GeometryEvolution::flow_step +
//                                        apply_flux_divergence +
//                                        enforce_consistency(DONT_REMOVE))
//   8. front retreat                    (eigen/vonMises/Hayhurst/thickness/
//                                        float-kill calving + constant
//                                        frontal melt; replica of
//                                        IceModel::front_retreat_step())
//   9. sea level + ocean update         + enforce_consistency(DONT_REMOVE)
//  10. surface update                   (test-F formulas: T = Tmin + ST*r,
//                                        M = exactFG(0,r,z,0).M * rho_ice)
//  11. source term                      (GeometryEvolution::source_term_step +
//                                        apply_mass_fluxes +
//                                        enforce_consistency(REMOVE_ICEBERGS)
//                                        + compute_geometry_change(calving))
//  12. hydrology update                 (hydrology::Routing)
//  13. bed deformation                  (bed::PointwiseIsostasy, 1-yr update
//                                        interval) + enforce_consistency if
//                                        the bed changed
//  14. time->step(dt)
//
// The initial state is the verification test-F geometry (Bueler, Brown,
// Lingle 2007): radially symmetric ice sheet on a flat bed, Lx = Ly = 900 km,
// Lz = 4000 m, 31 x 31 x 61 cells.  The enthalpy initial condition is
// computed from the exact test-F temperature field (via
// EnthalpyConverter::enthalpy_permissive), age = 0, till water thickness = 0,
// transportable water = 0, bed = 0, sea level = 0.  Deviations from a plain
// "pismv -test F" run (which needs an input file and the full IceModel
// machinery) are documented in stage1/runs/fullmodel.json.
//
// Boundary dumps (one directory per boundary under -dumps_dir, default
// stage1/dumps/fullmodel/):
//
//   meta.txt, parameters.csv, steps.csv      full-model summary
//   stress_balance/                          inputs_stepNN.nc + columns.csv
//   stress_balance/picard/                   columns.csv + step1_iterNN.nc
//   basal_strength/                          columns.csv
//   age/                                     inputs_stepNN.nc + columns.csv
//   energy/                                  inputs_stepNN.nc + columns.csv
//                                            + basal_melt_rate.csv
//   geometry/                                columns.csv
//   calving/                                 columns.csv
//   surface_ocean/                           columns.csv
//   hydrology/                               columns.csv
//   bed/                                     columns.csv
//
// Dump conventions follow the other stage-1 drivers: "# key = value" headers,
// "# columns = ..." column lists, a leading "step" column, and per-step
// NetCDF input files named inputs_stepNN.nc (one time record at the post-step
// model time).
//
// Build: see stage1/build/build_instrument.sh
// Run:   source stage1/runs/env.sh &&
//        stage1/instrument/instrument_icemodel -Mx 31 -My 31 -Mz 61 \
//            -n_steps 5 -dumps_dir stage1/dumps/fullmodel

#include <petsc.h>
#include <netcdf.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "pism/pism_config.hh" // pism::revision, pism::config_file

#include "pism/util/Component.hh"
#include "pism/util/Config.hh"
#include "pism/util/Context.hh"
#include "pism/util/EnthalpyConverter.hh"
#include "pism/util/Grid.hh"
#include "pism/util/Logger.hh"
#include "pism/util/Mask.hh"
#include "pism/util/MaxTimestep.hh"
#include "pism/util/Time.hh"
#include "pism/util/Units.hh"
#include "pism/util/error_handling.hh"
#include "pism/util/petscwrappers/PetscInitializer.hh"
#include "pism/util/petscwrappers/Vec.hh"
#include "pism/util/pism_options.hh"
#include "pism/util/pism_utilities.hh"
#include "pism/util/array/Array2D.hh"
#include "pism/util/array/Array3D.hh"
#include "pism/util/array/CellType.hh"
#include "pism/util/array/Scalar.hh"
#include "pism/util/array/Staggered.hh"
#include "pism/util/array/Vector.hh"
#include "pism/util/connected_components/label_components.hh"
#include "pism/util/io/SynchronousOutputWriter.hh"
#include "pism/util/io/io_helpers.hh"

#include "pism/age/AgeModel.hh"
#include "pism/basalstrength/MohrCoulombPointwise.hh"
#include "pism/basalstrength/MohrCoulombYieldStress.hh"
#include "pism/coupler/FrontalMelt.hh"
#include "pism/coupler/OceanModel.hh"
#include "pism/coupler/SeaLevel.hh"
#include "pism/coupler/frontalmelt/Constant.hh"
#include "pism/coupler/ocean/Constant.hh"
#include "pism/coupler/surface/Formulas.hh"
#include "pism/earth/BedDef.hh"
#include "pism/energy/BedThermalUnit.hh"
#include "pism/energy/EnergyModel.hh"
#include "pism/energy/EnthalpyModel.hh"
#include "pism/frontretreat/FrontRetreat.hh"
#include "pism/frontretreat/calving/CalvingAtThickness.hh"
#include "pism/frontretreat/calving/EigenCalving.hh"
#include "pism/frontretreat/calving/FloatKill.hh"
#include "pism/frontretreat/calving/HayhurstCalving.hh"
#include "pism/frontretreat/calving/StressCalving.hh"
#include "pism/frontretreat/calving/vonMisesCalving.hh"
#include "pism/frontretreat/util/IcebergRemover.hh"
#include "pism/frontretreat/util/remove_narrow_tongues.hh"
#include "pism/geometry/Geometry.hh"
#include "pism/geometry/GeometryEvolution.hh"
#include "pism/hydrology/Hydrology.hh"
#include "pism/hydrology/Routing.hh"
#include "pism/stressbalance/SSB_Modifier.hh"
#include "pism/stressbalance/StressBalance.hh"
#include "pism/stressbalance/ShallowStressBalance.hh"
#include "pism/stressbalance/sia/SIAFD.hh"
#include "pism/stressbalance/ssa/SSAFD.hh"
#include "pism/stressbalance/timestepping.hh"
#include "pism/verification/tests/exactTestsFG.hh"

static char help[] =
    "Stage-1 instrumentation driver for the full PISM model: chains all\n"
    "process components in IceModel::step() order on the verification test-F\n"
    "grid, dumping every component boundary per step to stage1/dumps/fullmodel/.\n\n";

namespace pism {

extern const char *revision; // defined in pism_config.cc (compiled in)

//! Declared in src/icemodel/IceModel.hh (free function; defined in energy.cc).
void bedrock_surface_temperature(const array::Scalar &sea_level,
                                 const array::CellType &cell_type,
                                 const array::Scalar &bed_topography,
                                 const array::Scalar &ice_thickness,
                                 const array::Scalar &basal_enthalpy,
                                 const array::Scalar &ice_surface_temperature,
                                 array::Scalar &result);

namespace {

// ---------------------------------------------------------------------------
// Output helpers (same pattern as the other instrument drivers)
// ---------------------------------------------------------------------------

std::ofstream open_output(const std::string &path) {
  std::ofstream out(path);
  if (not out) {
    throw std::runtime_error("Cannot open output file '" + path + "'");
  }
  out << std::setprecision(17);
  return out;
}

void header(std::ofstream &out, const std::string &key, const std::string &value) {
  out << "# " << key << " = " << value << "\n";
}

void write_meta(const std::shared_ptr<const Grid> &grid, int argc, char *argv[],
                const std::string &dir, const std::string &component, const std::string &desc,
                int n_steps) {
  std::ofstream meta = open_output(dir + "/meta.txt");
  header(meta, "pism_revision", pism::revision);
  header(meta, "pism_config_file", pism::config_file);
  header(meta, "component", component);
  header(meta, "description", desc);
  header(meta, "n_steps", std::to_string(n_steps));
  header(meta, "Mx", std::to_string(grid->Mx()));
  header(meta, "My", std::to_string(grid->My()));
  header(meta, "Mz", std::to_string(grid->Mz()));
  header(meta, "Lx", std::to_string(grid->Lx()));
  header(meta, "Ly", std::to_string(grid->Ly()));
  header(meta, "Lz", std::to_string(grid->Lz()));
  header(meta, "dx", std::to_string(grid->dx()));
  meta << "# command:";
  for (int i = 0; i < argc; ++i) {
    meta << " " << argv[i];
  }
  meta << "\n";
  meta.close();
}

void dump_all_parameters(const Config &config, const std::string &dir) {
  std::ofstream out = open_output(dir + "/parameters.csv");
  header(out, "description", "All configuration parameters used by the full-model run");
  header(out, "columns", "key,value");

  for (const auto &key : config.keys()) {
    if (key.size() > 6 and
        (key.compare(key.size() - 4, 4, "_doc") == 0 or
         key.compare(key.size() - 5, 5, "_type") == 0 or
         key.compare(key.size() - 6, 6, "_units") == 0 or
         key.compare(key.size() - 4, 4, "_opt") == 0 or
         key.compare(key.size() - 7, 7, "_option") == 0)) {
      continue;
    }
    try {
      const std::string type = config.type(key);
      if (type == "number") {
        out << key << "," << config.get_number(key) << " " << config.units(key) << "\n";
      } else if (type == "boolean") {
        out << key << "," << (config.get_flag(key) ? "true" : "false") << "\n";
      } else {
        out << key << "," << config.get_string(key) << "\n";
      }
    } catch (const std::exception &) {
      out << key << ",<unreadable>\n";
    }
  }
  out.close();
}

//! Write a set of arrays to a NetCDF file (one time record at the current
//! model time; same pattern as the other drivers).
void write_netcdf(const std::shared_ptr<const Context> &ctx, const std::string &path,
                  const std::vector<const array::Array *> &vecs) {
  auto writer = std::make_shared<SynchronousOutputWriter>(ctx->com(), *ctx->config());
  writer->initialize({}, true);
  OutputFile file(writer, path);

  auto time = ctx->time();
  file.define_variable(time->metadata());
  for (const auto *vec : vecs) {
    for (auto &var : vec->all_metadata()) {
      file.define_variable(var);
    }
  }
  file.append_time(time->current());
  for (const auto *vec : vecs) {
    vec->write(file);
  }
}

// ---------------------------------------------------------------------------
// Picard iteration recorder for the SSAFD solver
// ---------------------------------------------------------------------------

struct PicardIteration {
  int k;                  // outer (Picard) iteration number, 1-based
  int ksp_iterations;     // inner (KSP) iterations used in this outer step
  int reason;             // KSPConvergedReason
  double nuH_norm;        // |nuH|_2
  double nuH_norm_change; // |Delta nuH|_2
  double rel_change;      // |Delta nuH|_2 / |nuH|_2 (0 when nuH_norm == 0)
  double max_speed;       // max |(u,v)| over the domain after this update
};

class PicardRecorder {
public:
  // capture the full velocity + nuH fields (one copy per outer iteration);
  // enabled only for step 1 to keep the dump small
  bool save_fields = false;

  std::vector<PicardIteration> iterations;
  std::vector<std::shared_ptr<array::Vector1>> velocities;
  std::vector<std::shared_ptr<array::Staggered1>> nuHs;

  int final_outer_iterations = 0;
  int final_ksp_iterations_total = 0;
  double final_nuH_norm = 0.0;
  double final_nuH_norm_change = 0.0;

  void reset() {
    iterations.clear();
    velocities.clear();
    nuHs.clear();
    final_outer_iterations = 0;
    final_ksp_iterations_total = 0;
    final_nuH_norm = 0.0;
    final_nuH_norm_change = 0.0;
  }
};

// ---------------------------------------------------------------------------
// Instrumented SSAFD: replicates the SSAFD::solve() strategy chain verbatim
// (SSAFD.cc:260-560) and records the Picard iteration history.
// ---------------------------------------------------------------------------

class InstrumentedSSAFD : public stressbalance::SSAFD {
public:
  InstrumentedSSAFD(std::shared_ptr<const Grid> g) : SSAFD(g, false) {}

  PicardRecorder picard;

  const array::Staggered1 &nuH() const { return m_nuH; }
  const array::Staggered &hardness() const { return m_hardness; }
  const array::Vector &taud() const { return m_taud; }

protected:
  void record_iteration(int k, PetscInt ksp_iterations, KSPConvergedReason reason,
                        double nuH_norm, double nuH_norm_change) {
    double max_speed = 0.0;
    {
      array::AccessScope list{&m_velocity_global};
      for (auto p : m_grid->points()) {
        const int i = p.i(), j = p.j();
        max_speed = std::max(max_speed, m_velocity_global(i, j).magnitude());
      }
    }
    max_speed = GlobalMax(m_grid->com, max_speed);

    const double rel_change = (nuH_norm > 0.0) ? (nuH_norm_change / nuH_norm) : 0.0;
    picard.iterations.push_back({k, (int)ksp_iterations, (int)reason, nuH_norm,
                                 nuH_norm_change, rel_change, max_speed});

    if (picard.save_fields) {
      auto velocity = std::make_shared<array::Vector1>(m_grid, "ssa_velocity");
      velocity->copy_from(m_velocity);
      picard.velocities.push_back(velocity);

      auto nuH = std::make_shared<array::Staggered1>(m_grid, "nuH");
      nuH->copy_from(m_nuH);
      picard.nuHs.push_back(nuH);
    }
  }

  //! Verbatim copy of SSAFD::solve() (SSAFD.cc:260-316) with the recorder
  //! reset at the top.
  void solve(const stressbalance::Inputs &inputs) override {

    picard.reset();

    // These computations do not depend on the solution, so they need to
    // be done only once.
    initialize_iterations(inputs);

    // Store away old SSA velocity (it might be needed in case a solver
    // fails).
    m_velocity_old.copy_from(m_velocity);

    for (unsigned int k = 0; k < 3; ++k) {
      try {
        if (k == 0) {
          // default strategy
          picard_iteration(inputs, m_config->get_number("stress_balance.ssa.epsilon"), 1.0);

          break;
        }
        if (k == 1) {
          // try underrelaxing the iteration
          const double underrelax =
              m_config->get_number("stress_balance.ssa.fd.nuH_iter_failure_underrelaxation");
          m_log->message(
              1, "  re-trying with effective viscosity under-relaxation (parameter = %.2f) ...\n",
              underrelax);
          picard_iteration(inputs, m_config->get_number("stress_balance.ssa.epsilon"), underrelax);

          break;
        }
        if (k == 2) {
          // try over-regularization
          picard_strategy_regularization(inputs);

          break;
        }

        // if we reached this, then all strategies above failed
        write_system_petsc("all_strategies_failed");
        throw RuntimeError(PISM_ERROR_LOCATION, "all SSAFD strategies failed");
      } catch (PicardFailure &f) {
        // proceed to the next strategy
      }
    }

    if (m_config->get_flag("stress_balance.ssa.fd.extrapolate_at_margins")) {
      extrapolate_velocity(inputs.geometry->cell_type, m_velocity);
    }

    // Post-process velocities if the user asked for it:
    if (m_config->get_flag("stress_balance.ssa.fd.brutal_sliding")) {
      const double brutal_sliding_scaleFactor =
          m_config->get_number("stress_balance.ssa.fd.brutal_sliding_scale");
      m_velocity.scale(brutal_sliding_scaleFactor);

      m_velocity.update_ghosts();
    }
  }

  //! Verbatim copy of SSAFD::picard_iteration() (SSAFD.cc:318-347).
  void picard_iteration(const stressbalance::Inputs &inputs, double nuH_regularization,
                        double nuH_iter_failure_underrelax) {

    if (m_default_pc_failure_count < m_default_pc_failure_max_count) {
      // Give BJACOBI another shot if we haven't tried it enough yet

      try {
        pc_setup_bjacobi();
        picard_manager(inputs, nuH_regularization, nuH_iter_failure_underrelax);

      } catch (KSPFailure &f) {

        m_default_pc_failure_count += 1;

        m_log->message(1, "  re-trying using the Additive Schwarz preconditioner...\n");

        pc_setup_asm();

        m_velocity.copy_from(m_velocity_old);

        picard_manager(inputs, nuH_regularization, nuH_iter_failure_underrelax);
      }

    } else {
      // otherwise use ASM
      pc_setup_asm();

      picard_manager(inputs, nuH_regularization, nuH_iter_failure_underrelax);
    }
  }

  //! Verbatim copy of SSAFD::picard_manager() (SSAFD.cc:349-526) with a
  //! recorder hook after `outer_iterations = k + 1;` and totals at `done:`.
  void picard_manager(const stressbalance::Inputs &inputs, double nuH_regularization,
                      double nuH_iter_failure_underrelax) {
    PetscErrorCode ierr;
    // ksp_iterations should be a PetscInt because it is used in the
    // KSPGetIterationNumber() call below
    PetscInt ksp_iterations, ksp_iterations_total = 0, outer_iterations;
    KSPConvergedReason reason;
    // hoisted out of the loop (the original code declares them inside the
    // loop body) so that the recorder can use them at the `done:` label
    double nuH_norm = 0.0, nuH_norm_change = 0.0;

    int max_iterations =
        static_cast<int>(m_config->get_number("stress_balance.ssa.fd.max_iterations"));
    double ssa_relative_tolerance =
        m_config->get_number("stress_balance.ssa.fd.relative_convergence");
    bool verbose = m_log->get_threshold() >= 2, very_verbose = m_log->get_threshold() > 2;

    // set the initial guess:
    m_velocity_global.copy_from(m_velocity);

    m_stdout_ssa.clear();

    {
      array::AccessScope scope{&m_velocity};
      compute_nuH(inputs.geometry->ice_thickness, m_cell_type, m_velocity.array(), m_hardness,
                  nuH_regularization, m_nuH);
    }

    if (m_nuh_viewer != nullptr) {
      update_nuH_viewers(m_nuH);
    }

    // outer loop
    for (int k = 0; k < max_iterations; ++k) {

      if (very_verbose) {
        m_stdout_ssa += pism::printf("  %2d:", k);
      }

      // assemble (or re-assemble) matrix, which depends on updated viscosity
      assemble_matrix(inputs, m_velocity, m_nuH, m_cell_type, m_A);

      if (very_verbose) {
        m_stdout_ssa += "A:";
      }

      // Call PETSc to solve linear system by iterative method; "inner iteration":
      ierr = KSPSetOperators(m_KSP, m_A, m_A);
      PISM_CHK(ierr, "KSPSetOperator");

      ierr = KSPSolve(m_KSP, m_rhs.vec(), m_velocity_global.vec());
      PISM_CHK(ierr, "KSPSolve");

      // Check if diverged; report to standard out about iteration
      ierr = KSPGetConvergedReason(m_KSP, &reason);
      PISM_CHK(ierr, "KSPGetConvergedReason");

      if (reason < 0) {
        // KSP diverged
        m_log->message(1, "PISM WARNING:  KSPSolve() reports 'diverged'; reason = %d = '%s'\n",
                       reason, KSPConvergedReasons[reason]);

        write_system_petsc("kspdivergederror");

        // Tell the caller that we failed. (The caller might try again,
        // though.)
        throw KSPFailure(KSPConvergedReasons[reason]);
      }

      // report on KSP success; the "inner" iteration is done
      ierr = KSPGetIterationNumber(m_KSP, &ksp_iterations);
      PISM_CHK(ierr, "KSPGetIterationNumber");

      ksp_iterations_total += ksp_iterations;

      if (very_verbose) {
        m_stdout_ssa += pism::printf("S:%d,%d: ", (int)ksp_iterations, reason);
      }

      // limit ice speed
      {
        auto max_speed = m_config->get_number("stress_balance.ssa.fd.max_speed", "m second-1");
        int high_speed_counter = 0;

        array::AccessScope list{&m_velocity_global};

        for (auto p : m_grid->points()) {
          const int i = p.i(), j = p.j();

          auto speed = m_velocity_global(i, j).magnitude();

          if (speed > max_speed) {
            m_velocity_global(i, j) *= max_speed / speed;
            high_speed_counter += 1;
          }
        }

        high_speed_counter = GlobalSum(m_grid->com, high_speed_counter);

        if (high_speed_counter > 0) {
          m_log->message(2, "  SSA speed was capped at %d locations\n", high_speed_counter);
        }
      }

      // Communicate so that we have stencil width for evaluation of effective
      // viscosity on next "outer" iteration (and geometry etc. if done):
      // Note that copy_from() updates ghosts of m_velocity.
      m_velocity.copy_from(m_velocity_global);

      // update viscosity
      {
        nuH_norm = 0.0;
        nuH_norm_change = 0.0;
        // in preparation of measuring change of effective viscosity:
        m_nuH_old.copy_from(m_nuH);

        {
          array::AccessScope scope{&m_velocity};
          compute_nuH(inputs.geometry->ice_thickness, m_cell_type, m_velocity.array(), m_hardness,
                      nuH_regularization, m_nuH);
        }

        if (nuH_iter_failure_underrelax != 1.0) {
          m_nuH.scale(nuH_iter_failure_underrelax);
          m_nuH.add(1.0 - nuH_iter_failure_underrelax, m_nuH_old);
        }
        auto norm       = compute_nuH_norm(m_nuH, m_nuH_old);
        nuH_norm        = norm[0];
        nuH_norm_change = norm[1];
      }

      if (m_nuh_viewer != nullptr) {
        update_nuH_viewers(m_nuH);
      }

      if (very_verbose) {
        m_stdout_ssa += pism::printf("|nu|_2, |Delta nu|_2/|nu|_2 = %10.3e %10.3e\n", nuH_norm,
                                     nuH_norm_change / nuH_norm);

        // assume that high verbosity shows interest in immediate
        // feedback about SSA iterations
        m_log->message(2, m_stdout_ssa);

        m_stdout_ssa.clear();
      }

      outer_iterations = k + 1;

      // record the Picard iteration history
      record_iteration((int)outer_iterations, ksp_iterations, reason, nuH_norm, nuH_norm_change);

      // check for viscosity convergence
      if (nuH_norm == 0 || nuH_norm_change / nuH_norm < ssa_relative_tolerance) {
        goto done;
      }
    } // outer loop (k)

    // If we're here, it means that we exceeded max_iterations and still
    // failed.

    throw PicardFailure(pism::printf("effective viscosity not converged after %d iterations\n"
                                     "with nuH_regularization=%8.2e.",
                                     max_iterations, nuH_regularization));

  done:

    // record the final totals
    picard.final_outer_iterations = (int)outer_iterations;
    picard.final_ksp_iterations_total = (int)ksp_iterations_total;
    picard.final_nuH_norm = nuH_norm;
    picard.final_nuH_norm_change = nuH_norm_change;

    if (very_verbose) {
      auto tempstr =
          pism::printf("... =%5d outer iterations, ~%3.1f KSP iterations each\n",
                       (int)outer_iterations, ((double)ksp_iterations_total) / outer_iterations);
      m_stdout_ssa += tempstr;
    } else if (verbose) {
      // at default verbosity, just record last nuH_norm_change and iterations
      auto tempstr =
          pism::printf("%5d outer iterations, ~%3.1f KSP iterations each\n", (int)outer_iterations,
                       ((double)ksp_iterations_total) / outer_iterations);

      m_stdout_ssa += tempstr;
    }

    if (verbose) {
      m_stdout_ssa = "  SSA: " + m_stdout_ssa;
    }
  }

  //! Verbatim copy of SSAFD::picard_strategy_regularization() (SSAFD.cc:528-560).
  void picard_strategy_regularization(const stressbalance::Inputs &inputs) {
    // this has no units; epsilon goes up by this ratio when previous value failed
    const double DEFAULT_EPSILON_MULTIPLIER_SSA = 4.0;
    double nuH_regularization                   = m_config->get_number("stress_balance.ssa.epsilon");
    unsigned int k = 0, max_tries = 5;

    if (nuH_regularization <= 0.0) {
      throw PicardFailure("will not attempt over-regularization of nuH\n"
                          "because nuH_regularization == 0.0.");
    }

    while (k < max_tries) {
      m_velocity.copy_from(m_velocity_old);
      m_log->message(1, "  re-trying with nuH_regularization multiplied by %8.2f...\n",
                     DEFAULT_EPSILON_MULTIPLIER_SSA);

      nuH_regularization *= DEFAULT_EPSILON_MULTIPLIER_SSA;

      try {
        // 1.0 is the under-relaxation parameter
        picard_iteration(inputs, nuH_regularization, 1.0);
        // if this call succeeded, stop over-regularizing
        break;
      } catch (PicardFailure &f) {
        k += 1;

        if (k == max_tries) {
          throw PicardFailure("exceeded the max. number of nuH over-regularization attempts");
        }
      }
    }
  }
};

// ---------------------------------------------------------------------------
// Instrumented enthalpy model: expose the protected state so the initial
// condition can be set directly from the exact test-F temperature field
// (bypassing EnergyModel::initialize(), which bootstraps the enthalpy from
// the surface temperature).
// ---------------------------------------------------------------------------

class InstrumentedEnthalpyModel : public energy::EnthalpyModel {
public:
  InstrumentedEnthalpyModel(std::shared_ptr<const Grid> g,
                            std::shared_ptr<const stressbalance::StressBalance> sb)
      : EnthalpyModel(g, sb) {}

  void set_enthalpy(const array::Array3D &E) {
    m_ice_enthalpy.copy_from(E);
    m_ice_enthalpy.update_ghosts();
  }

  void set_basal_melt_rate(const array::Scalar &b) {
    m_basal_melt_rate.copy_from(b);
  }
};

// ---------------------------------------------------------------------------
// Instrumented calving models: expose the strain-rate fields used to compute
// the calving rates (m_strain_rates is protected in StressCalving).
// ---------------------------------------------------------------------------

class InstrumentedEigenCalving : public calving::EigenCalving {
public:
  InstrumentedEigenCalving(std::shared_ptr<const Grid> g) : EigenCalving(g) {}

  const array::Array2D<stressbalance::PrincipalStrainRates> &strain_rates() const {
    return m_strain_rates;
  }
};

class InstrumentedVonMisesCalving : public calving::vonMisesCalving {
public:
  InstrumentedVonMisesCalving(std::shared_ptr<const Grid> g,
                              std::shared_ptr<const rheology::FlowLaw> flow_law)
      : vonMisesCalving(g, flow_law) {}

  const array::Array2D<stressbalance::PrincipalStrainRates> &strain_rates() const {
    return m_strain_rates;
  }
};

// ---------------------------------------------------------------------------
// Instrumented yield stress model: expose the till friction angle.
// ---------------------------------------------------------------------------

class InstrumentedMohrCoulombYieldStress : public MohrCoulombYieldStress {
public:
  InstrumentedMohrCoulombYieldStress(std::shared_ptr<const Grid> g)
      : MohrCoulombYieldStress(g) {}

  const array::Scalar &till_phi() const { return m_till_phi; }
};

// ---------------------------------------------------------------------------
// Instrumented pointwise isostasy: expose the load state.
// ---------------------------------------------------------------------------

class InstrumentedPointwiseIsostasy : public bed::PointwiseIsostasy {
public:
  InstrumentedPointwiseIsostasy(std::shared_ptr<const Grid> g) : PointwiseIsostasy(g) {}

  const array::Scalar &load() const { return m_load; }
  const array::Scalar &load_last() const { return m_load_last; }
};

// ---------------------------------------------------------------------------
// Test-F surface model: replicate surface::Verification::update_FG() (with
// the ice-density scaling of Verification::update_impl()).
// ---------------------------------------------------------------------------

class TestFSurface : public surface::PSFormulas {
public:
  TestFSurface(std::shared_ptr<const Grid> g) : PSFormulas(g) {}

protected:
  void init_impl(const Geometry &geometry) override {
    // initialize the surface fields using the current geometry
    update(geometry, time().current(), 0.0);
  }

  void update_impl(const Geometry &geometry, double t, double dt) override {
    (void)geometry;
    (void)t;
    (void)dt;

    const double Tmin = 223.15, ST = 1.67e-5, LforFG = 750000.0;
    const double ablationRateOutside = 0.02; // m year-1
    const double secpera = 3.15569259747e7;  // seconds per 365-day year

    array::AccessScope list{m_mass_flux.get(), m_temperature.get()};

    for (auto p : m_grid->points()) {
      const int i = p.i(), j = p.j();

      // avoid singularity at origin
      const double r = std::max(grid::radius(*m_grid, i, j), 1.0);

      (*m_temperature)(i, j) = Tmin + ST * r;

      if (r > LforFG - 1.0) {
        // if (essentially) outside of sheet
        (*m_mass_flux)(i, j) = -ablationRateOutside / secpera;
      } else {
        (*m_mass_flux)(i, j) = exactFG(0.0, r, m_grid->z(), 0.0).M;
      }
    }

    // convert from [m second-1] to [kg m-2 s-1]
    m_mass_flux->scale(m_config->get_number("constants.ice.density"));
  }
};

// ---------------------------------------------------------------------------
// Replicas of IceModel helper methods (verbatim, operating on the driver's
// objects instead of IceModel members).
// ---------------------------------------------------------------------------

//! Replica of IceModel::identify_open_ocean() (frontretreat.cc:42-85).
void identify_open_ocean(const array::CellType &cell_type, array::Scalar1 &result) {

  array::AccessScope list{&cell_type, &result};

  auto grid = cell_type.grid();

  const int water = 1;
  const int water_reachable_from_domain_edge = 2;

  // assume that ice-free ocean points at the edge of the domain belong to the "global
  // ocean"
  for (auto p : grid->points()) {
    const int i = p.i(), j = p.j();

    if (cell_type.ice_free_ocean(i, j)) {
      result(i, j) = water;

      if (grid::domain_edge(*grid, i, j)) {
        result(i, j) = water_reachable_from_domain_edge;
      }
    } else {
      result(i, j) = 0.0;
    }
  }

  connected_components::label_isolated(result, water_reachable_from_domain_edge);

  // now `result` contains ones in "ice free ocean" cells that are not connected to the edge
  // of the domain and zeros elsewhere

  // create a mask that contains ones at "ice free ocean" locations connected to the edge
  // of the domain and zeros elsewhere:
  for (auto p : grid->points()) {
    const int i = p.i(), j = p.j();

    if (cell_type.ice_free_ocean(i, j) and result.as_int(i, j) == 0) {
      result(i, j) = 1;
    } else {
      result(i, j) = 0;
    }
  }

  result.update_ghosts();
}

//! Replica of IceModel::combine_basal_melt_rate() (energy.cc:85-118).
void combine_basal_melt_rate(const Geometry &geometry, const array::Scalar &shelf_base_mass_flux,
                             const array::Scalar &grounded_basal_melt_rate, const Config &config,
                             const std::shared_ptr<const Grid> &grid, array::Scalar &result) {

  const bool sub_gl = (config.get_flag("geometry.grounded_cell_fraction") and
                       config.get_flag("energy.basal_melt.use_grounded_cell_fraction"));

  array::AccessScope list{&geometry.cell_type, &grounded_basal_melt_rate,
                          &shelf_base_mass_flux, &result};
  if (sub_gl) {
    list.add(geometry.cell_grounded_fraction);
  }

  double ice_density = config.get_number("constants.ice.density");

  for (auto p : grid->points()) {
    const int i = p.i(), j = p.j();

    double lambda = 1.0; // 1.0 corresponds to the grounded case
    // Note: here we convert shelf base mass flux from [kg m-2 s-1] to [m s-1]:
    const double M_shelf_base = shelf_base_mass_flux(i, j) / ice_density;

    // Use the fractional floatation mask to adjust the basal melt
    // rate near the grounding line:
    if (sub_gl) {
      lambda = geometry.cell_grounded_fraction(i, j);
    } else if (geometry.cell_type.ocean(i, j)) {
      lambda = 0.0;
    }
    result(i, j) = lambda * grounded_basal_melt_rate(i, j) + (1.0 - lambda) * M_shelf_base;
  }
}

//! Replica of IceModel::compute_geometry_change() (frontretreat.cc:337-361).
void compute_geometry_change(const array::Scalar &thickness, const array::Scalar &Href,
                             const array::Scalar &thickness_old, const array::Scalar &Href_old,
                             bool add_values, array::Scalar &output,
                             const std::shared_ptr<const Grid> &grid) {

  array::AccessScope list{&thickness, &thickness_old, &Href, &Href_old, &output};

  for (auto p : grid->points()) {
    const int i = p.i(), j = p.j();

    const double H_old = thickness_old(i, j) + Href_old(i, j),
                 H_new = thickness(i, j) + Href(i, j),
                 change = H_new - H_old;

    if (add_values) {
      output(i, j) += change;
    } else {
      output(i, j) = change;
    }
  }
}

//! Replica of IceModel::enforce_consistency_of_geometry() (IceModel.cc:299-334).
//! `iceberg_remover` is null in this configuration (geometry.remove_icebergs =
//! no), so the iceberg-removal branch is inert, but it is kept for fidelity.
void enforce_consistency_of_geometry(Geometry &geometry, const array::Scalar1 &bc_mask,
                                     calving::IcebergRemover *iceberg_remover,
                                     const array::Scalar &bed_elevation,
                                     const array::Scalar &sea_level_elevation,
                                     const Config &config, const std::shared_ptr<const Grid> &grid,
                                     bool remove_icebergs) {

  geometry.bed_elevation.copy_from(bed_elevation);
  geometry.sea_level_elevation.copy_from(sea_level_elevation);

  if (iceberg_remover != nullptr and remove_icebergs) {
    // The iceberg remover has to use the same mask as the stress balance code, hence the
    // stress-balance-related threshold here.
    geometry.ensure_consistency(config.get_number("stress_balance.ice_free_thickness_standard"));

    iceberg_remover->update(bc_mask, geometry.cell_type, geometry.ice_thickness);
    // The call above modifies ice thickness and updates the mask accordingly, but we re-compute the
    // mask (we need to use a different threshold).
  }

  // This will ensure that ice area specific volume is zero if ice thickness is greater
  // than zero, then compute new surface elevation and mask.
  geometry.ensure_consistency(config.get_number("geometry.ice_free_thickness_standard"));

  if (remove_icebergs) {
    // clean up partially-filled cells that are not next to ice
    array::AccessScope list{&geometry.ice_area_specific_volume, &geometry.cell_type};

    for (auto p : grid->points()) {
      const int i = p.i(), j = p.j();

      if (geometry.ice_area_specific_volume(i, j) > 0.0 and
          not geometry.cell_type.next_to_ice(i, j)) {
        geometry.ice_area_specific_volume(i, j) = 0.0;
      }
    }
  }
}

//! Per-mechanism thickness removals captured by the front-retreat replica.
struct FrontRetreatTrace {
  array::Scalar removed_rates;      // m removed by retreat-rate calving (incl.
                                    // narrow-tongue removal)
  array::Scalar removed_float_kill; // m removed by float-kill calving
  array::Scalar removed_thickness;  // m removed by thickness-threshold calving

  FrontRetreatTrace(const std::shared_ptr<const Grid> &grid)
      : removed_rates(grid, "removed_rates"), removed_float_kill(grid, "removed_float_kill"),
        removed_thickness(grid, "removed_thickness") {}

  void reset() {
    removed_rates.set(0.0);
    removed_float_kill.set(0.0);
    removed_thickness.set(0.0);
  }
};

//! Extra inputs the front-retreat replica needs beyond the IceModel members.
struct FrontRetreatContext {
  const array::Vector1 *velocity = nullptr; // shallow (SSA) velocity
  const array::Array3D *enthalpy = nullptr; // ice enthalpy
  const array::Scalar *bed_elevation = nullptr;
  const array::Scalar *sea_level_elevation = nullptr;
};

//! Replica of IceModel::front_retreat_step() (frontretreat.cc:87-322).
//! `trace` captures per-mechanism removals; `open_ocean_mask`, `retreat_rate`,
//! `flux_magnitude`, `modified_cell_type`, `old_H`, `old_Href` are work arrays.
void front_retreat_step(double t, double dt, Geometry &geometry,
                        const array::Scalar1 &ice_thickness_bc_mask,
                        calving::EigenCalving *eigen_calving,
                        calving::HayhurstCalving *hayhurst, calving::vonMisesCalving *vonmises,
                        calving::FloatKill *float_kill,
                        calving::CalvingAtThickness *thickness_calving,
                        frontalmelt::FrontalMelt *frontal_melt, FrontRetreat *front_retreat,
                        const array::Vector &hydrology_flux, const FrontRetreatContext &fc,
                        const Config &config, const std::shared_ptr<const Grid> &grid,
                        array::Scalar1 &open_ocean_mask, array::Scalar &retreat_rate,
                        array::Scalar &flux_magnitude, array::Scalar &modified_cell_type,
                        array::Scalar &old_H, array::Scalar &old_Href,
                        array::Scalar &thickness_change_frontal_melt,
                        array::Scalar &thickness_change_calving, FrontRetreatTrace &trace) {

  bool retreat_rate_based_calving = eigen_calving or vonmises or hayhurst;
  bool calving_is_active = retreat_rate_based_calving or float_kill or thickness_calving;
  bool frontal_melt_only_open_ocean = config.get_flag("frontal_melt.open_ocean_margins_only");

  if (calving_is_active or (frontal_melt and frontal_melt_only_open_ocean)) {
    identify_open_ocean(geometry.cell_type, open_ocean_mask);
  } else {
    open_ocean_mask.set(1.0);
  }

  // compute retreat rates due to eigencalving, von Mises calving, Hayhurst calving,
  // and frontal melt.
  // We do this first to make sure that all three mechanisms use the same ice geometry.
  {
    if (eigen_calving) {
      eigen_calving->update(geometry.cell_type, *fc.velocity);
    }

    if (hayhurst) {
      hayhurst->update(geometry.cell_type, geometry.ice_thickness, geometry.sea_level_elevation,
                       geometry.bed_elevation);
    }

    if (vonmises) {
      // FIXME: consider computing vertically-averaged hardness here and providing that
      // instead of using ice thickness and enthalpy.
      vonmises->update(geometry.cell_type, geometry.ice_thickness, *fc.velocity, *fc.enthalpy);
    }

    if (frontal_melt) {
      compute_magnitude(hydrology_flux, flux_magnitude);

      FrontalMeltInputs inputs;

      inputs.geometry = &geometry;
      inputs.subglacial_water_flux = &flux_magnitude;

      frontal_melt->update(inputs, t, dt);
    }
  }

  // frontal melt
  if (frontal_melt) {
    assert(front_retreat);

    old_H.copy_from(geometry.ice_thickness);
    old_Href.copy_from(geometry.ice_area_specific_volume);

    retreat_rate.copy_from(frontal_melt->retreat_rate());

    if (frontal_melt_only_open_ocean) {
      array::AccessScope list{&retreat_rate, &open_ocean_mask};

      for (auto p : grid->points()) {
        const int i = p.i(), j = p.j();

        if (open_ocean_mask(i, j) < 0.5) {
          retreat_rate(i, j) = 0.0;
        }
      }
    }

    // apply the frontal melt rate
    front_retreat->update_geometry(dt, geometry, ice_thickness_bc_mask, retreat_rate,
                                   geometry.ice_area_specific_volume, geometry.ice_thickness);
    bool add_values = false;
    compute_geometry_change(geometry.ice_thickness, geometry.ice_area_specific_volume, old_H,
                            old_Href, add_values, thickness_change_frontal_melt, grid);
  } else {
    thickness_change_frontal_melt.set(0.0);
  }

  // calving
  if (calving_is_active) {

    old_H.copy_from(geometry.ice_thickness);
    old_Href.copy_from(geometry.ice_area_specific_volume);

    // retreat-rate-based calving parameterizations:
    if (retreat_rate_based_calving) {
      assert(front_retreat);

      retreat_rate.set(0.0);

      if (eigen_calving) {
        retreat_rate.add(1.0, eigen_calving->calving_rate());
      }

      if (hayhurst) {
        retreat_rate.add(1.0, hayhurst->calving_rate());
      }

      if (vonmises) {
        retreat_rate.add(1.0, vonmises->calving_rate());
      }

      // modify the retreat rate to avoid calving into "holes" in ice shelves that are not
      // connected to the open ocean
      {
        array::AccessScope list{&open_ocean_mask, &retreat_rate};

        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();

          if (open_ocean_mask(i, j) < 0.5) {
            retreat_rate(i, j) = 0.0;
          }
        }
      }

      // capture the state before retreat-rate calving is applied
      array::Scalar before(grid, "before_rates");
      before.copy_from(geometry.ice_thickness);
      before.add(1.0, geometry.ice_area_specific_volume);

      front_retreat->update_geometry(dt, geometry, ice_thickness_bc_mask, retreat_rate,
                                     geometry.ice_area_specific_volume, geometry.ice_thickness);

      auto thickness_threshold = config.get_number("stress_balance.ice_free_thickness_standard");

      geometry.ensure_consistency(thickness_threshold);

      if (eigen_calving or vonmises or hayhurst) {
        remove_narrow_tongues(geometry, geometry.ice_thickness);

        geometry.ensure_consistency(thickness_threshold);
      }

      // thickness removed by the retreat-rate mechanisms (incl. narrow-tongue
      // removal and consistency cleanup)
      {
        array::AccessScope list{&before, &geometry.ice_thickness,
                                &geometry.ice_area_specific_volume, &trace.removed_rates};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const double after =
              geometry.ice_thickness(i, j) + geometry.ice_area_specific_volume(i, j);
          trace.removed_rates(i, j) = std::max(before(i, j) - after, 0.0);
        }
      }
    }

    // calving using local geometry (usually calving one grid cell per time step)
    {
      // create a modified cell type mask to avoid calving into holes in ice shelves that
      // are not connected to the open ocean
      {
        const auto &cell_type = geometry.cell_type;

        array::AccessScope list{&modified_cell_type, &cell_type, &open_ocean_mask};

        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();

          if (cell_type.ice_free_ocean(i, j) and open_ocean_mask(i, j) < 0.5) {
            // This modification will ensure that cells next to *these* ice free ocean
            // cells will not be considered "marginal" and so thickness threshold and
            // float-kill parameterizations will not apply.
            modified_cell_type(i, j) = MASK_UNKNOWN;
          } else {
            modified_cell_type(i, j) = cell_type(i, j);
          }
        }
      }

      if (float_kill) {
        array::Scalar before(grid, "before_float_kill");
        before.copy_from(geometry.ice_thickness);
        before.add(1.0, geometry.ice_area_specific_volume);

        float_kill->update(modified_cell_type, geometry.ice_thickness);

        {
          array::AccessScope list{&before, &geometry.ice_thickness,
                                  &geometry.ice_area_specific_volume, &trace.removed_float_kill};
          for (auto p : grid->points()) {
            const int i = p.i(), j = p.j();
            const double after =
                geometry.ice_thickness(i, j) + geometry.ice_area_specific_volume(i, j);
            trace.removed_float_kill(i, j) = std::max(before(i, j) - after, 0.0);
          }
        }
      }

      if (thickness_calving) {
        array::Scalar before(grid, "before_thickness");
        before.copy_from(geometry.ice_thickness);
        before.add(1.0, geometry.ice_area_specific_volume);

        thickness_calving->update(t, dt, modified_cell_type, geometry.ice_thickness);

        {
          array::AccessScope list{&before, &geometry.ice_thickness,
                                  &geometry.ice_area_specific_volume, &trace.removed_thickness};
          for (auto p : grid->points()) {
            const int i = p.i(), j = p.j();
            const double after =
                geometry.ice_thickness(i, j) + geometry.ice_area_specific_volume(i, j);
            trace.removed_thickness(i, j) = std::max(before(i, j) - after, 0.0);
          }
        }
      }
    }

    bool add_values = false;
    compute_geometry_change(geometry.ice_thickness, geometry.ice_area_specific_volume, old_H,
                            old_Href, add_values, thickness_change_calving, grid);
  } else {
    thickness_change_calving.set(0.0);
  }

  // Changes above may create icebergs; here we remove them and account for additional
  // mass losses.
  {
    old_H.copy_from(geometry.ice_thickness);
    old_Href.copy_from(geometry.ice_area_specific_volume);

    // NOTE: the iceberg remover is null in this configuration
    // (geometry.remove_icebergs = no), so this is just the consistency
    // cleanup.
    enforce_consistency_of_geometry(geometry, ice_thickness_bc_mask, nullptr, *fc.bed_elevation,
                                    *fc.sea_level_elevation, config, grid, true);

    bool add_values = true;
    compute_geometry_change(geometry.ice_thickness, geometry.ice_area_specific_volume, old_H,
                            old_Href, add_values, thickness_change_calving, grid);
  }
}

//! Replica of IceModel::max_timestep() (timestepping.cc:101-241) for this
//! configuration: front-retreat CFL disabled (geometry.front_retreat.use_cfl
//! = false), no scalar/spatial diagnostics, no "hit_multiples", skipping
//! disabled (time_stepping.skip.enabled = no).
struct TimesteppingInfo {
  double dt;
  std::string reason;
  unsigned int skip_counter;
};

TimesteppingInfo compute_max_timestep(const std::map<std::string, const Component *> &submodels,
                                      const stressbalance::StressBalance &stress_balance,
                                      const Config &config, const Time &time_obj,
                                      const std::shared_ptr<const Grid> &grid,
                                      unsigned int counter) {

  const double current_time = time_obj.current();

  std::vector<MaxTimestep> restrictions;

  // get time-stepping restrictions from sub-models
  for (auto m : submodels) {
    restrictions.push_back(m.second->max_timestep(current_time));
  }

  const char *end = "end of the run";
  const char *max = "max";

  // Always consider the maximum allowed time-step length.
  double max_timestep = config.get_number("time_stepping.maximum_time_step", "seconds");
  if (max_timestep > 0.0) {
    restrictions.push_back(MaxTimestep(max_timestep, max));
  }

  // Never go past the end of a run.
  const double time_to_end = time_obj.end() - current_time;
  if (time_to_end > 0.0) {
    restrictions.push_back(MaxTimestep(time_to_end, end));
  }

  // reporting (replicas of scalar_diagnostics_max_timestep(),
  // spatial_diagnostics_max_timestep() and snapshots_max_timestep();
  // all infinite because no diagnostics/snapshots are configured, but they
  // are part of the vector passed to std::sort and therefore affect the
  // tie-breaking order of equal restrictions)
  {
    restrictions.push_back(MaxTimestep("reporting (-scalar_times)"));
    restrictions.push_back(MaxTimestep("reporting (-spatial_times)"));
    restrictions.push_back(MaxTimestep("reporting (-save_times)"));
  }

  // mass continuity stability criteria
  if (config.get_flag("geometry.update.enabled")) {
    auto cfl = stress_balance.max_timestep_cfl_2d();

    restrictions.push_back(MaxTimestep(cfl.dt_max.value(), "2D CFL"));
    restrictions.push_back(max_timestep_diffusivity(
        stress_balance.max_diffusivity(), grid->dx(), grid->dy(),
        config.get_number("time_stepping.adaptive_ratio")));
  }

  // sort time step restrictions to find the strictest one
  std::sort(restrictions.begin(), restrictions.end());

  // note that restrictions has at least 2 elements
  // the first element is the max time step we can take
  assert(restrictions.size() >= 2);
  auto dt_max = restrictions[0];
  auto dt_other = restrictions[1];

  TimesteppingInfo result;
  result.dt = dt_max.value();
  result.reason = (dt_max.description() + " (overrides " + dt_other.description() + ")");
  result.skip_counter = 0;

  double resolution = config.get_number("time_stepping.resolution", "seconds");

  // the "skipping" mechanism (time_stepping.skip.enabled = no, so the
  // counter never changes)
  {
    if (dt_max.description() == "diffusivity" and counter == 0) {
      result.skip_counter = 0;
    } else {
      result.skip_counter = counter;
    }

    // "max" and "end of the run" limit the "big" time-step (in
    // the context of the "skipping" mechanism), so we might need to
    // reset the skip_counter_result to 1.
    if (set_member(dt_max.description(), {max, end}) and counter > 1) {
      result.skip_counter = 1;
    }
  }

  if (resolution > 0.0) {
    double dt = std::floor(result.dt * resolution) / resolution;

    // Ensure that the resulting time step is never zero. This may happen if the length of
    // the run is not an integer multiple of "resolution".
    if (dt >= resolution) {
      result.dt = dt;
    }
  }

  return result;
}

//! Create the minimal NetCDF-3 input file for the thickness-calving model
//! (same as instrument_calving.cc).
void create_thickness_calving_input_file(const std::string &path) {
  int ncid;
  if (nc_create(path.c_str(), NC_CLOBBER, &ncid) != NC_NOERR) {
    throw RuntimeError(PISM_ERROR_LOCATION,
                       "Cannot create the thickness-calving input file '" + path + "'");
  }
  int dim_x = 0, dim_y = 0, dim_t = 0, var_t = 0;
  if (nc_def_dim(ncid, "x", 1, &dim_x) != NC_NOERR or
      nc_def_dim(ncid, "y", 1, &dim_y) != NC_NOERR or
      nc_def_dim(ncid, "time", NC_UNLIMITED, &dim_t) != NC_NOERR or
      nc_def_var(ncid, "time", NC_DOUBLE, 1, &dim_t, &var_t) != NC_NOERR or
      nc_enddef(ncid) != NC_NOERR) {
    nc_close(ncid);
    throw RuntimeError(PISM_ERROR_LOCATION,
                       "Cannot define variables in the thickness-calving input file '" + path + "'");
  }
  const double t0 = 0.0;
  if (nc_put_var_double(ncid, var_t, &t0) != NC_NOERR) {
    nc_close(ncid);
    throw RuntimeError(PISM_ERROR_LOCATION,
                       "Cannot write to the thickness-calving input file '" + path + "'");
  }
  nc_close(ncid);
}

} // namespace
} // namespace pism

int main(int argc, char *argv[]) {

  using namespace pism;

  MPI_Comm com = MPI_COMM_WORLD;
  petsc::Initializer petsc(argc, argv, help);
  com = MPI_COMM_WORLD;

  try {
    std::shared_ptr<Context> ctx = context_from_options(com, "icemodel_full");
    auto config = ctx->config();
    auto sys = ctx->unit_system();

    // ------------------------------------------------------------------
    // Configuration overrides (applied *before* set_config_from_options()
    // so that command-line options win).
    // ------------------------------------------------------------------
    config->set_string("stress_balance.model", "ssa+sia");
    config->set_string("stress_balance.ssa.flow_law", "arr");
    config->set_string("stress_balance.sia.flow_law", "arr");
    config->set_number("stress_balance.ssa.enhancement_factor", 1.0);
    config->set_number("stress_balance.sia.enhancement_factor", 1.0);
    config->set_number("stress_balance.sia.bed_smoother.range", 0.0);

    config->set_string("energy.model", "enthalpy");
    config->set_number("grid.Mbz", 1); // no thermal bedrock layer (BTU_Minimal)
    config->set_flag("age.enabled", true);

    config->set_string("hydrology.model", "routing");

    config->set_string("bed_deformation.model", "iso");

    // Note: set_number() stores the value *in the units declared for the
    // key* (no conversion), so convert from seconds into the key units.
    // "one 365-day year" = 31536000 s exactly; udunits "years" is the
    // Julian year (365.2425 d), which would NOT land on the 1-yr bed
    // update interval boundary.
    const double one_365day_year = 31536000.0; // s
    config->set_number(
        "bed_deformation.update_interval",
        units::convert(sys, one_365day_year, "seconds",
                       config->units("bed_deformation.update_interval")));

    config->set_number(
        "time_stepping.maximum_time_step",
        units::convert(sys, one_365day_year, "seconds",
                       config->units("time_stepping.maximum_time_step")));

    // calving subset covered by stage2/calving.esm
    config->set_string("calving.methods",
                       "eigen_calving,vonmises_calving,hayhurst_calving,thickness_calving,float_kill");
    config->set_number("calving.eigen_calving.K", 3.0e16);        // m s (Levermann et al.)
    config->set_number("calving.thickness_calving.threshold", 300.0); // m

    // constant frontal melt (requires the partial-cell scheme)
    config->set_string("frontal_melt.models", "constant");
    config->set_flag("geometry.part_grid.enabled", true);

    set_config_from_options(*config);
    config->resolve_filenames();

    // ------------------------------------------------------------------
    // Options
    // ------------------------------------------------------------------
    const int n_steps = options::Integer("-n_steps", "Number of full-model steps to run", 5);
    std::string dumps_dir =
        options::String("-dumps_dir", "Parent output directory", "stage1/dumps/fullmodel");

    const std::vector<std::string> subdirs = {"",              "/stress_balance",
                                              "/stress_balance/picard", "/basal_strength",
                                              "/age",          "/energy",
                                              "/geometry",     "/calving",
                                              "/surface_ocean", "/hydrology",
                                              "/bed"};
    for (const auto &sub : subdirs) {
      const std::string cmd = "mkdir -p " + dumps_dir + sub;
      if (std::system(cmd.c_str()) != 0) {
        throw RuntimeError(PISM_ERROR_LOCATION, "Cannot create the output directories");
      }
    }

    // thickness-calving input file (contains no "thickness_calving_threshold"
    // variable, so init() falls back to the constant threshold)
    const std::string threshold_file = dumps_dir + "/thickness_threshold_input.nc";
    create_thickness_calving_input_file(threshold_file);
    config->set_string("calving.thickness_calving.file", threshold_file);

    // ------------------------------------------------------------------
    // Grid: verification test-F domain
    // ------------------------------------------------------------------
    grid::Parameters P(*config);
    P.Lx = 900.0e3;
    P.Ly = P.Lx;
    const double Lz = 4000.0;
    const unsigned int Mz = config->get_number("grid.Mz");
    P.z = grid::compute_vertical_levels(Lz, Mz, grid::EQUAL);
    P.ownership_ranges_from_options(*config, ctx->size());

    auto grid = std::make_shared<Grid>(ctx, P);

    // ------------------------------------------------------------------
    // Initial geometry: exact test-F ice sheet on a flat bed
    // ------------------------------------------------------------------
    const double LforFG = 750000.0; // test-F ice-sheet radius (m)

    Geometry geometry(grid);
    geometry.sea_level_elevation.set(0.0);
    geometry.bed_elevation.set(0.0);
    {
      array::AccessScope list{&geometry.ice_thickness};
      for (auto p : grid->points()) {
        const int i = p.i(), j = p.j();
        const double r = std::max(grid::radius(*grid, i, j), 1.0);
        geometry.ice_thickness(i, j) = (r > LforFG - 1.0) ? 0.0 : exactFG(0.0, r, grid->z(), 0.0).H;
      }
      geometry.ice_thickness.update_ghosts();
      geometry.ice_surface_elevation.copy_from(geometry.ice_thickness);
      geometry.ice_surface_elevation.update_ghosts();
    }
    geometry.ensure_consistency(config->get_number("geometry.ice_free_thickness_standard"));

    // ------------------------------------------------------------------
    // Initial enthalpy: from the exact test-F temperature field
    // ------------------------------------------------------------------
    auto EC = ctx->enthalpy_converter();

    const int WIDE_STENCIL = config->get_number("grid.max_stencil_width");
    const double ice_rho = config->get_number("constants.ice.density"),
                 ice_c = config->get_number("constants.ice.specific_heat_capacity"),
                 Tmin = 223.15, ST = 1.67e-5; // exact test-F surface temperature T_s(r)=Tmin+ST*r

    array::Array3D enthalpy(grid, "enthalpy", array::WITH_GHOSTS, grid->z(), WIDE_STENCIL);
    {
      array::AccessScope list{&geometry.ice_thickness, &enthalpy};

      for (auto p : grid->points()) {
        const int i = p.i(), j = p.j();
        const double r = std::max(grid::radius(*grid, i, j), 1.0);
        const double H = geometry.ice_thickness(i, j);
        const bool in_sheet = (r <= LforFG - 1.0);

        TestFGParameters F(grid->Mz());
        if (in_sheet) {
          F = exactFG(0.0, r, grid->z(), 0.0);
        }

        double *E_ij = enthalpy.get_column(i, j);

        for (unsigned int k = 0; k < grid->Mz(); ++k) {
          if (in_sheet) {
            const double depth = H - grid->z(k);
            E_ij[k] = EC->enthalpy_permissive(F.T[k], 0.0, EC->pressure(depth));
          } else {
            E_ij[k] = EC->enthalpy_permissive(Tmin + ST * r, 0.0, 0.0);
          }
        }
      }
      enthalpy.update_ghosts();
    }

    // ice thickness BC mask: no Dirichlet BCs, so all zeros
    auto ice_thickness_bc_mask = std::make_shared<array::Scalar1>(grid, "ice_thickness_bc_mask");
    ice_thickness_bc_mask->set(0.0);

    // ------------------------------------------------------------------
    // Components (construction order mirrors IceModel::allocate_submodels()
    // + model_state_setup()).
    // ------------------------------------------------------------------

    // stress balance: SSA (instrumented) + SIA modifier ("ssa+sia")
    auto ssa = std::make_shared<InstrumentedSSAFD>(grid);
    std::shared_ptr<stressbalance::ShallowStressBalance> sliding = ssa;
    auto sia = std::make_shared<stressbalance::SIAFD>(grid);
    std::shared_ptr<stressbalance::SSB_Modifier> modifier = sia;
    auto stress_balance =
        std::make_shared<stressbalance::StressBalance>(grid, sliding, modifier);

    // age + energy take the stress-balance pointer (needed for the 3-D CFL)
    auto age_model = std::make_shared<AgeModel>(grid, stress_balance);
    auto energy_model = std::make_shared<InstrumentedEnthalpyModel>(grid, stress_balance);
    auto hydrology = std::make_shared<hydrology::Routing>(grid);
    auto yield_stress = std::make_shared<InstrumentedMohrCoulombYieldStress>(grid);
    auto btu = energy::BedThermalUnit::FromOptions(grid, ctx);
    auto beddef = std::make_shared<InstrumentedPointwiseIsostasy>(grid);
    auto sea_level = std::make_shared<ocean::sea_level::SeaLevel>(grid);
    auto ocean = std::make_shared<ocean::Constant>(grid);
    auto surface = std::make_shared<TestFSurface>(grid);
    auto geometry_evolution = std::make_shared<GeometryEvolution>(grid);

    // calving + frontal melt (init_calving / init_frontal_melt replicas)
    auto eigen_calving = std::make_shared<InstrumentedEigenCalving>(grid);
    auto vonmises_calving = std::make_shared<InstrumentedVonMisesCalving>(
        grid, stress_balance->shallow()->flow_law());
    auto hayhurst_calving = std::make_shared<calving::HayhurstCalving>(grid);
    auto thickness_calving = std::make_shared<calving::CalvingAtThickness>(grid);
    auto float_kill_calving = std::make_shared<calving::FloatKill>(grid);
    auto front_retreat = std::make_shared<FrontRetreat>(grid);
    auto frontal_melt = std::make_shared<frontalmelt::Constant>(grid);

    // submodel registry (used by the max_timestep replica; the map keys
    // match IceModel's exactly -- including "bed deformation",
    // "geometry_evolution" and "stress balance" -- so the std::map
    // iteration order and therefore the tie-breaking of equal time-step
    // restrictions are the same as in the C++ model)
    std::map<std::string, const Component *> submodels;
    submodels["age model"] = age_model.get();
    submodels["basal yield stress"] = yield_stress.get();
    submodels["bed deformation"] = beddef.get();
    submodels["bedrock thermal model"] = btu.get();
    submodels["eigen calving"] = eigen_calving.get();
    submodels["energy balance model"] = energy_model.get();
    submodels["float kill calving"] = float_kill_calving.get();
    submodels["frontal melt"] = frontal_melt.get();
    submodels["geometry_evolution"] = geometry_evolution.get();
    submodels["Hayhurst calving"] = hayhurst_calving.get();
    submodels["ocean model"] = ocean.get();
    submodels["sea level forcing"] = sea_level.get();
    submodels["stress balance"] = stress_balance.get();
    submodels["subglacial hydrology"] = hydrology.get();
    submodels["surface process model"] = surface.get();
    submodels["thickness threshold calving"] = thickness_calving.get();
    submodels["von Mises calving"] = vonmises_calving.get();

    // ------------------------------------------------------------------
    // Initialization (mirrors IceModel::model_state_setup() for INIT_OTHER)
    // ------------------------------------------------------------------

    // sea level first
    sea_level->init(geometry);

    // bed deformation (INIT_OTHER: bed stays at its initial value, here 0)
    beddef->init(InputOptions(INIT_OTHER, "", 0), geometry.ice_thickness,
                 sea_level->elevation());

    // consistency of the initial geometry (copies bed + sea level into the
    // geometry and computes the mask; the iceberg remover is null)
    enforce_consistency_of_geometry(geometry, *ice_thickness_bc_mask, nullptr,
                                    beddef->bed_elevation(), sea_level->elevation(), *config, grid,
                                    true);

    // ocean
    ocean->init(geometry);

    // surface
    surface->init(geometry);

    // subglacial hydrology: W_till = W = P = 0 (bootstrapping defaults)
    {
      array::Scalar W_till(grid, "tillwat"), W(grid, "bwat"), P(grid, "bwp");
      W_till.set(config->get_number("bootstrapping.defaults.tillwat"));
      W.set(config->get_number("bootstrapping.defaults.bwat"));
      P.set(config->get_number("bootstrapping.defaults.bwp"));
      hydrology->init(W_till, W, P);
    }

    // basal yield stress (needs till water thickness)
    {
      YieldStressInputs inputs;
      inputs.geometry = &geometry;
      inputs.till_water_thickness = &hydrology->till_water_thickness();
      inputs.subglacial_water_thickness = &hydrology->subglacial_water_thickness();
      yield_stress->init(inputs);
    }
    const array::Scalar &tauc = yield_stress->basal_material_yield_stress();

    // bedrock thermal unit
    btu->init(InputOptions(INIT_OTHER, "", 0));

    // age: age = 0 everywhere
    age_model->init(InputOptions(INIT_OTHER, "", 0));

    // energy: enthalpy from the exact test-F temperature, basal melt rate 0
    // (bypasses EnergyModel::initialize(), which bootstraps the enthalpy
    // from the surface temperature)
    {
      array::Scalar bmelt0(grid, "bmelt");
      bmelt0.set(config->get_number("bootstrapping.defaults.bmelt"));
      energy_model->set_enthalpy(enthalpy);
      energy_model->set_basal_melt_rate(bmelt0);
    }

    // stress balance init (has to happen after the enthalpy field is set)
    stress_balance->init();

    // calving + frontal melt init (mirrors init_calving()/init_frontal_melt())
    eigen_calving->init();
    vonmises_calving->init();
    hayhurst_calving->init();
    thickness_calving->init();
    float_kill_calving->init();
    frontal_melt->init(geometry);
    // note: init_frontal_melt() in IceModel creates front_retreat only if
    // needed; we create it unconditionally (same behavior for this config)

    // ------------------------------------------------------------------
    // Work arrays
    // ------------------------------------------------------------------
    array::Scalar basal_melt_rate(grid, "bmelt_combined"), // combined basal melt rate (m/s)
        bedtoptemp(grid, "bedtoptemp"),                    // bedrock top temperature
        basal_enthalpy(grid, "basal_enthalpy"), sliding_speed(grid, "sliding_speed"),
        H_sb(grid, "thk_sb"), surface_sb(grid, "usurf_sb"), bed_sb(grid, "topg_sb"),
        tauc_sb(grid, "tauc_sb"), bmelt_sb(grid, "bmelt_sb"), wcp_sb(grid, "wcp_sb"),
        H_in(grid, "H_in"), H_flow(grid, "H_flow"), H_calving(grid, "H_calving"),
        H_out(grid, "H_out"), W_till_in(grid, "W_till_in"), W_till_out(grid, "W_till_out"),
        W_in(grid, "W_in"), W_out(grid, "W_out"), topg_in(grid, "topg_in"),
        topg_out(grid, "topg_out"), old_H(grid, "old_H"), old_Href(grid, "old_Href"),
        retreat_rate(grid, "retreat_rate"), flux_magnitude(grid, "flux_magnitude"),
        modified_cell_type(grid, "modified_cell_type"), thickness_change_calving(grid, "dH_calving"),
        thickness_change_frontal_melt(grid, "dH_frontal_melt"), load(grid, "load"),
        load_last(grid, "load_last");
    array::Scalar1 open_ocean_mask(grid, "open_ocean_mask");
    array::CellType1 mask_sb(grid, "mask_sb");
    array::Array3D E_in(grid, "enthalpy_in", array::WITH_GHOSTS, grid->z(), WIDE_STENCIL),
        age_in(grid, "age_in", array::WITH_GHOSTS, grid->z(), WIDE_STENCIL);

    FrontRetreatTrace trace(grid);

    // ------------------------------------------------------------------
    // Output files (columns.csv files are appended to per step)
    // ------------------------------------------------------------------
    write_meta(grid, argc, argv, dumps_dir, "full PISM model (all components)",
               "Chained IceModel::step() components on the test-F grid; per-step "
               "boundary dumps",
               n_steps);
    dump_all_parameters(*config, dumps_dir);

    auto steps_csv = open_output(dumps_dir + "/steps.csv");
    header(steps_csv, "description",
           "Full-model summary per step: time, dt + reason, integral diagnostics");
    header(steps_csv, "columns",
           "step,t_seconds,t_365day_years,dt_seconds,dt_reason,ice_volume_m3,max_H_m,"
           "max_speed_m_per_s,max_tauc_Pa,max_bmelt_m_per_s,max_age_s,max_w_m_per_s,"
           "calving_volume_change_m3,frontal_melt_volume_change_m3,bed_max_change_m,"
           "total_water_m3");

    auto stress_csv = open_output(dumps_dir + "/stress_balance/columns.csv");
    header(stress_csv, "description",
           "Stress balance boundary, per cell: pre-step geometry (H, surface, bed, mask), "
           "tauc, post-update SSA+SIA velocity, basal frictional heating, driving stress, "
           "effective viscosity nuH and hardness (staggered, x/y components), combined "
           "basal melt rate, ocean water column pressure");
    header(stress_csv, "columns",
           "step,i,j,x,y,H,surface,bed,mask,tauc,u,v,speed,F_b,taud_x,taud_y,nuH_x,nuH_y,"
           "hardness_x,hardness_y,bmelt,water_column_pressure");

    auto picard_csv = open_output(dumps_dir + "/stress_balance/picard/columns.csv");
    header(picard_csv, "description",
           "SSAFD Picard iteration history per step: outer iteration k, inner (KSP) "
           "iterations, KSPConvergedReason, |nuH|_2, |Delta nuH|_2, relative change, max "
           "speed; a totals row with k = -1 summarizes the step");
    header(picard_csv, "columns",
           "step,k,ksp_iterations,reason,nuH_norm,nuH_norm_change,rel_change,max_speed");

    auto basal_csv = open_output(dumps_dir + "/basal_strength/columns.csv");
    header(basal_csv, "description",
           "Basal strength boundary, per cell: post-update till water thickness W_till, "
           "transportable water W, till friction angle phi, yield stress tauc, and the "
           "effective pressure N_till recomputed with MohrCoulombPointwise::"
           "effective_pressure()");
    header(basal_csv, "columns", "step,i,j,x,y,H,W_till,W,phi,tauc,N_till");

    auto age_csv = open_output(dumps_dir + "/age/columns.csv");
    header(age_csv, "description",
           "Age boundary, per (i,j,k): geometry, the 3-D velocity field consumed, age "
           "before/after the update (s)");
    header(age_csv, "columns", "step,i,j,x,y,r,H,k,z,u3,v3,w3,age_in,age_out");

    auto energy_csv = open_output(dumps_dir + "/energy/columns.csv");
    header(energy_csv, "description",
           "Energy boundary, per (i,j,k): geometry, surface temperature, bedrock heat "
           "flux through the top of the bedrock layer, basal frictional heating, strain "
           "heating, 3-D velocity, enthalpy before/after, bedrock top temperature");
    header(energy_csv, "columns",
           "step,i,j,x,y,r,H,k,z,surface_temp,basal_heat_flux,F_b,sigma,u3,v3,w3,E_in,E_out,"
           "bedtoptemp");

    auto bmelt_csv = open_output(dumps_dir + "/energy/basal_melt_rate.csv");
    header(bmelt_csv, "description",
           "Combined basal melt rate (m/s ice-equivalent) used by the mass-continuity, "
           "stress-balance (vertical velocity) and hydrology steps; post-step dump");
    header(bmelt_csv, "columns", "step,i,j,x,y,basal_melt_rate");

    auto geometry_csv = open_output(dumps_dir + "/geometry/columns.csv");
    header(geometry_csv, "description",
           "Geometry (mass continuity) boundary, per cell: H_in (start of step), H_flow "
           "(after flow_step), H_calving (after front retreat), H_out (after surface "
           "source term), final Href, final mask, conservation error, flux divergence, "
           "top/bottom surface mass balance (tsmb/bsmb), and per-mechanism thickness "
           "changes (dH_flow, dH_calving, dH_frontal_melt)");
    header(geometry_csv, "columns",
           "step,i,j,x,y,H_in,H_flow,H_calving,H_out,Href,mask,conservation_error,"
           "flux_divergence,tsmb,bsmb,dH_flow,dH_calving,dH_frontal_melt");

    auto calving_csv = open_output(dumps_dir + "/calving/columns.csv");
    header(calving_csv, "description",
           "Calving/frontal-melt boundary, per cell: mask, H (after front retreat), "
           "eigen-calving strain-rate invariants and rate, von Mises calving strain-rate "
           "invariants and rate, Hayhurst rate, frontal-melt retreat rate, the combined "
           "retreat rate applied to the geometry, per-mechanism removed thickness "
           "(retreat-rate / float-kill / thickness-threshold), and the open-ocean mask");
    header(calving_csv, "columns",
           "step,i,j,x,y,mask,H,eigen1,eigen2,vonmises_e1,vonmises_e2,eigen_rate,"
           "vonmises_rate,hayhurst_rate,frontal_melt_rate,retreat_rate,removed_rates,"
           "removed_float_kill,removed_thickness,open_ocean");

    auto surface_csv = open_output(dumps_dir + "/surface_ocean/columns.csv");
    header(surface_csv, "description",
           "Surface + ocean boundary, per cell: test-F surface mass balance (kg m^-2 s^-1) "
           "and temperature, dummy accumulation/melt/runoff, ocean shelf-base temperature "
           "and mass flux, water column pressure, sea level elevation");
    header(surface_csv, "columns",
           "step,i,j,x,y,smb,surface_temp,accumulation,melt,runoff,shelf_base_temp,"
           "shelf_base_mass_flux,water_column_pressure,sea_level");

    auto hydrology_csv = open_output(dumps_dir + "/hydrology/columns.csv");
    header(hydrology_csv, "description",
           "Hydrology boundary, per cell: till water thickness and transportable water "
           "before/after the update, overburden pressure, the advective flux (u/v), and "
           "the basal sliding speed input");
    header(hydrology_csv, "columns",
           "step,i,j,x,y,W_till_in,W_till_out,W_in,W_out,overburden,flux_u,flux_v,"
           "sliding_speed");

    auto bed_csv = open_output(dumps_dir + "/bed/columns.csv");
    header(bed_csv, "description",
           "Bed deformation boundary, per cell: bed elevation before/after the update, "
           "uplift (m/s), time-averaged load over the interval ending at this step "
           "(the load passed to update_impl) and the load at the previous update "
           "(ice-equivalent meters); on steps without an update, topg_out = topg_in "
           "and load/load_last hold the last update's values");
    header(bed_csv, "columns", "step,i,j,x,y,topg_in,topg_out,uplift,load,load_last");

    // ------------------------------------------------------------------
    // Main time-stepping loop (replicates IceModel::step())
    // ------------------------------------------------------------------
    double m_t_TempAge = 0.0, m_dt_TempAge = 0.0;
    bool new_bed_elevation = true; // matches the IceModel constructor
    unsigned int skip_countdown = 0;

    for (int step = 1; step <= n_steps; ++step) {

      const double current_time = ctx->time()->current();
      const bool updateAtDepth = (skip_countdown == 0);

      std::cout << "step " << step << " of " << n_steps << ": t = " << current_time << " s\n";

      // --- 1. combine basal melt rate ------------------------------------
      combine_basal_melt_rate(geometry, ocean->shelf_base_mass_flux(),
                              energy_model->basal_melt_rate(), *config, grid, basal_melt_rate);

      // --- 2. stress balance update --------------------------------------
      // capture the pre-step state (inputs)
      H_sb.copy_from(geometry.ice_thickness);
      surface_sb.copy_from(geometry.ice_surface_elevation);
      bed_sb.copy_from(geometry.bed_elevation);
      mask_sb.copy_from(geometry.cell_type);
      tauc_sb.copy_from(tauc);
      bmelt_sb.copy_from(basal_melt_rate);
      wcp_sb.copy_from(ocean->average_water_column_pressure());

      ssa->picard.save_fields = (step == 1);

      {
        stressbalance::Inputs inputs;
        inputs.geometry = &geometry;
        inputs.new_bed_elevation = new_bed_elevation;
        inputs.basal_melt_rate = &basal_melt_rate;
        inputs.basal_yield_stress = &tauc;
        inputs.water_column_pressure = &ocean->average_water_column_pressure();
        inputs.enthalpy = &energy_model->enthalpy();
        inputs.age = &age_model->age();

        stress_balance->update(inputs, updateAtDepth);
      }

      const array::Vector &velocity2d = stress_balance->advective_velocity();
      const array::Array3D &u3 = stress_balance->velocity_u(), &v3 = stress_balance->velocity_v(),
                           &w3 = stress_balance->velocity_w();
      const array::Scalar &F_b = stress_balance->basal_frictional_heating();
      const array::Array3D &sigma = stress_balance->volumetric_strain_heating();

      // dump the stress-balance boundary
      {
        const std::vector<const array::Array *> sb_vecs = {
            &H_sb, &surface_sb, &bed_sb, &mask_sb, &tauc_sb, &velocity2d,
            &F_b,  &ssa->taud(), &ssa->nuH(), &ssa->hardness(), &bmelt_sb, &wcp_sb};
        write_netcdf(ctx, dumps_dir + "/stress_balance/inputs_step" + std::to_string(step) + ".nc",
                     sb_vecs);

        array::AccessScope list{&H_sb, &surface_sb, &bed_sb, &mask_sb, &tauc_sb, &velocity2d,
                                &F_b, &ssa->taud(), &ssa->nuH(), &ssa->hardness(), &bmelt_sb,
                                &wcp_sb};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const auto &taud = ssa->taud()(i, j);
          const auto &vel = velocity2d(i, j);
          const double speed = vel.magnitude();
          stress_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                     << "," << H_sb(i, j) << "," << surface_sb(i, j) << "," << bed_sb(i, j)
                     << "," << mask_sb.as_int(i, j) << "," << tauc_sb(i, j) << "," << vel.u << ","
                     << vel.v << "," << speed << "," << F_b(i, j) << "," << taud.u << "," << taud.v
                     << "," << ssa->nuH()(i, j, 0) << "," << ssa->nuH()(i, j, 1) << ","
                     << ssa->hardness()(i, j, 0) << "," << ssa->hardness()(i, j, 1) << ","
                     << bmelt_sb(i, j) << "," << wcp_sb(i, j) << "\n";
        }
      }

      // dump the Picard iteration history
      {
        for (const auto &it : ssa->picard.iterations) {
          picard_csv << step << "," << it.k << "," << it.ksp_iterations << "," << it.reason
                     << "," << it.nuH_norm << "," << it.nuH_norm_change << "," << it.rel_change
                     << "," << it.max_speed << "\n";
        }
        picard_csv << step << ",-1," << ssa->picard.final_ksp_iterations_total << ",done,"
                   << ssa->picard.final_nuH_norm << "," << ssa->picard.final_nuH_norm_change
                   << ","
                   << (ssa->picard.final_nuH_norm > 0.0
                           ? ssa->picard.final_nuH_norm_change / ssa->picard.final_nuH_norm
                           : 0.0)
                   << ",0\n";

        // full field copies for step 1 (one file per outer iteration)
        if (step == 1) {
          for (size_t k = 0; k < ssa->picard.velocities.size(); ++k) {
            const std::string iter = (k < 9 ? "0" : "") + std::to_string(k + 1);
            array::Scalar nuH_x(grid, "nuH_x"), nuH_y(grid, "nuH_y");
            {
              const auto &nuH = *ssa->picard.nuHs[k];
              array::AccessScope list{&nuH, &nuH_x, &nuH_y};
              for (auto p : grid->points()) {
                const int i = p.i(), j = p.j();
                nuH_x(i, j) = nuH(i, j, 0);
                nuH_y(i, j) = nuH(i, j, 1);
              }
            }
            const std::vector<const array::Array *> picard_vecs = {
                ssa->picard.velocities[k].get(), &nuH_x, &nuH_y};
            write_netcdf(ctx, dumps_dir + "/stress_balance/picard/step1_iter" + iter + ".nc",
                         picard_vecs);
          }
        }
      }

      // --- 3. max timestep -------------------------------------------------
      auto dt_info = compute_max_timestep(submodels, *stress_balance, *config, *ctx->time(), grid,
                                          skip_countdown);
      const double dt = dt_info.dt;
      skip_countdown = dt_info.skip_counter;

      std::cout << "  dt = " << dt << " s, reason: " << dt_info.reason << "\n";

      // --- 4. basal yield stress update -----------------------------------
      {
        YieldStressInputs inputs;
        inputs.geometry = &geometry;
        inputs.till_water_thickness = &hydrology->till_water_thickness();
        inputs.subglacial_water_thickness = &hydrology->subglacial_water_thickness();
        yield_stress->update(inputs, current_time, dt);
      }

      // dump the basal strength boundary
      {
        const array::Scalar &W_till = hydrology->till_water_thickness();
        const array::Scalar &W = hydrology->subglacial_water_thickness();

        MohrCoulombPointwise pointwise(config);
        const double delta =
            config->get_number("basal_yield_stress.mohr_coulomb.till_effective_fraction_overburden");
        const double g = config->get_number("constants.standard_gravity");

        array::AccessScope list{&geometry.ice_thickness, &W_till, &W, &yield_stress->till_phi(),
                                &tauc};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const double P_overburden = ice_rho * g * geometry.ice_thickness(i, j);
          const double N_till = pointwise.effective_pressure(delta, P_overburden, W_till(i, j));
          basal_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                    << "," << geometry.ice_thickness(i, j) << "," << W_till(i, j) << ","
                    << W(i, j) << "," << yield_stress->till_phi()(i, j) << "," << tauc(i, j)
                    << "," << N_till << "\n";
        }
      }

      m_dt_TempAge += dt;

      // --- 5. age update ---------------------------------------------------
      if (age_model and updateAtDepth) {
        AgeModelInputs inputs;
        inputs.ice_thickness = &geometry.ice_thickness;
        inputs.u3 = &u3;
        inputs.v3 = &v3;
        inputs.w3 = &w3;

        age_in.copy_from(age_model->age());

        age_model->update(m_t_TempAge, m_dt_TempAge, inputs);
      }

      // dump the age boundary
      {
        const array::Array3D &age_out = age_model->age();
        const std::vector<const array::Array *> age_vecs = {&geometry.ice_thickness, &u3, &v3,
                                                            &w3, &age_in, &age_out};
        write_netcdf(ctx, dumps_dir + "/age/inputs_step" + std::to_string(step) + ".nc", age_vecs);

        array::AccessScope list{&geometry.ice_thickness, &u3, &v3, &w3, &age_in, &age_out};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const double r = std::max(grid::radius(*grid, i, j), 1.0);
          const double H = geometry.ice_thickness(i, j);
          const double *u_ij = u3.get_column(i, j), *v_ij = v3.get_column(i, j),
                       *w_ij = w3.get_column(i, j), *ain_ij = age_in.get_column(i, j),
                       *aout_ij = age_out.get_column(i, j);
          for (unsigned int k = 0; k < grid->Mz(); ++k) {
            age_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                    << "," << r << "," << H << "," << k << "," << grid->z(k) << "," << u_ij[k]
                    << "," << v_ij[k] << "," << w_ij[k] << "," << ain_ij[k] << "," << aout_ij[k]
                    << "\n";
          }
        }
      }

      // --- 6. energy step --------------------------------------------------
      // (replica of IceModel::energy_step(): bedrock thermal model step +
      // energy model update)
      {
        const array::Scalar &surface_temp = surface->temperature();

        extract_surface(energy_model->enthalpy(), 0.0, basal_enthalpy);

        bedrock_surface_temperature(geometry.sea_level_elevation, geometry.cell_type,
                                    geometry.bed_elevation, geometry.ice_thickness,
                                    basal_enthalpy, surface_temp, bedtoptemp);

        btu->update(bedtoptemp, current_time, dt);

        E_in.copy_from(energy_model->enthalpy());

        energy::Inputs einputs;
        einputs.cell_type = &geometry.cell_type;
        einputs.basal_frictional_heating = &F_b;
        einputs.basal_heat_flux = &btu->flux_through_top_surface();
        einputs.ice_thickness = &geometry.ice_thickness;
        einputs.surface_liquid_fraction = &surface->liquid_water_fraction();
        einputs.shelf_base_temp = &ocean->shelf_base_temperature();
        einputs.surface_temp = &surface_temp;
        einputs.till_water_thickness = &hydrology->till_water_thickness();
        einputs.volumetric_heating_rate = &sigma;
        einputs.u3 = &u3;
        einputs.v3 = &v3;
        einputs.w3 = &w3;
        einputs.check();

        energy_model->update(current_time, dt, einputs);
      }

      // dump the energy boundary
      {
        const array::Array3D &E_out = energy_model->enthalpy();
        const array::Scalar &surface_temp = surface->temperature();

        const std::vector<const array::Array *> energy_vecs = {
            &geometry.ice_surface_elevation, &geometry.ice_thickness, &geometry.bed_elevation,
            &geometry.cell_type,             &surface_temp,           &btu->flux_through_top_surface(),
            &F_b,                            &sigma,                  &u3,
            &v3,                             &w3,                     &E_in,
            &E_out,                          &bedtoptemp};
        write_netcdf(ctx, dumps_dir + "/energy/inputs_step" + std::to_string(step) + ".nc",
                     energy_vecs);

        array::AccessScope list{&geometry.ice_thickness, &surface_temp,
                                &btu->flux_through_top_surface(), &F_b, &sigma, &u3, &v3, &w3,
                                &E_in, &E_out, &bedtoptemp};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const double r = std::max(grid::radius(*grid, i, j), 1.0);
          const double H = geometry.ice_thickness(i, j);
          const double *u_ij = u3.get_column(i, j), *v_ij = v3.get_column(i, j),
                       *w_ij = w3.get_column(i, j), *sig_ij = sigma.get_column(i, j),
                       *ein_ij = E_in.get_column(i, j), *eout_ij = E_out.get_column(i, j);
          for (unsigned int k = 0; k < grid->Mz(); ++k) {
            energy_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                       << "," << r << "," << H << "," << k << "," << grid->z(k) << ","
                       << surface_temp(i, j) << "," << btu->flux_through_top_surface()(i, j)
                       << "," << F_b(i, j) << "," << sig_ij[k] << "," << u_ij[k] << "," << v_ij[k]
                       << "," << w_ij[k] << "," << ein_ij[k] << "," << eout_ij[k] << ","
                       << bedtoptemp(i, j) << "\n";
          }
        }

        // basal melt rate (energy model output; grounded part of the combined rate)
        {
          const array::Scalar &bmelt = energy_model->basal_melt_rate();
          array::AccessScope list{&bmelt};
          for (auto p : grid->points()) {
            const int i = p.i(), j = p.j();
            bmelt_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                      << "," << bmelt(i, j) << "\n";
          }
        }
      }

      // --- 7. mass continuity (flow step) -----------------------------------
      H_in.copy_from(geometry.ice_thickness);

      geometry_evolution->reset();
      geometry_evolution->flow_step(geometry, dt, stress_balance->advective_velocity(),
                                    stress_balance->diffusive_flux(), *ice_thickness_bc_mask);
      geometry_evolution->apply_flux_divergence(geometry);

      enforce_consistency_of_geometry(geometry, *ice_thickness_bc_mask, nullptr,
                                      beddef->bed_elevation(), sea_level->elevation(), *config,
                                      grid, false);

      H_flow.copy_from(geometry.ice_thickness);

      // --- 8. front retreat ------------------------------------------------
      trace.reset();
      thickness_change_calving.set(0.0);
      thickness_change_frontal_melt.set(0.0);

      {
        FrontRetreatContext fc;
        fc.velocity = &stress_balance->shallow()->velocity();
        fc.enthalpy = &energy_model->enthalpy();
        fc.bed_elevation = &beddef->bed_elevation();
        fc.sea_level_elevation = &sea_level->elevation();

        front_retreat_step(current_time, dt, geometry, *ice_thickness_bc_mask,
                           eigen_calving.get(), hayhurst_calving.get(), vonmises_calving.get(),
                           float_kill_calving.get(), thickness_calving.get(), frontal_melt.get(),
                           front_retreat.get(), hydrology->flux(), fc, *config, grid,
                           open_ocean_mask, retreat_rate, flux_magnitude, modified_cell_type,
                           old_H, old_Href, thickness_change_frontal_melt,
                           thickness_change_calving, trace);
      }

      H_calving.copy_from(geometry.ice_thickness);

      // dump the calving boundary
      {
        array::AccessScope list{&geometry.cell_type, &geometry.ice_thickness,
                                &eigen_calving->strain_rates(), &vonmises_calving->strain_rates(),
                                &eigen_calving->calving_rate(), &vonmises_calving->calving_rate(),
                                &hayhurst_calving->calving_rate(), &frontal_melt->retreat_rate(),
                                &retreat_rate, &trace.removed_rates, &trace.removed_float_kill,
                                &trace.removed_thickness, &open_ocean_mask};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const auto &eig = eigen_calving->strain_rates()(i, j);
          const auto &vm = vonmises_calving->strain_rates()(i, j);
          calving_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                      << "," << geometry.cell_type.as_int(i, j) << ","
                      << geometry.ice_thickness(i, j) << "," << eig.eigen1 << "," << eig.eigen2
                      << "," << vm.eigen1 << "," << vm.eigen2 << ","
                      << eigen_calving->calving_rate()(i, j) << ","
                      << vonmises_calving->calving_rate()(i, j) << ","
                      << hayhurst_calving->calving_rate()(i, j) << ","
                      << frontal_melt->retreat_rate()(i, j) << "," << retreat_rate(i, j) << ","
                      << trace.removed_rates(i, j) << "," << trace.removed_float_kill(i, j)
                      << "," << trace.removed_thickness(i, j) << "," << open_ocean_mask(i, j)
                      << "\n";
        }
      }

      // --- 9. sea level + ocean --------------------------------------------
      sea_level->update(geometry, current_time, dt);
      {
        ocean::Inputs oinputs;
        oinputs.geometry = &geometry;
        ocean->update(oinputs, current_time, dt);
      }
      enforce_consistency_of_geometry(geometry, *ice_thickness_bc_mask, nullptr,
                                      beddef->bed_elevation(), sea_level->elevation(), *config,
                                      grid, false);

      // --- 10. surface ------------------------------------------------------
      surface->update(geometry, current_time, dt);

      // dump the surface + ocean boundary
      {
        array::AccessScope list{&surface->mass_flux(), &surface->temperature(),
                                &surface->accumulation(), &surface->melt(), &surface->runoff(),
                                &ocean->shelf_base_temperature(), &ocean->shelf_base_mass_flux(),
                                &ocean->average_water_column_pressure(), &sea_level->elevation()};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          surface_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                      << "," << surface->mass_flux()(i, j) << "," << surface->temperature()(i, j)
                      << "," << surface->accumulation()(i, j) << "," << surface->melt()(i, j)
                      << "," << surface->runoff()(i, j) << ","
                      << ocean->shelf_base_temperature()(i, j) << ","
                      << ocean->shelf_base_mass_flux()(i, j) << ","
                      << ocean->average_water_column_pressure()(i, j) << ","
                      << sea_level->elevation()(i, j) << "\n";
        }
      }

      // --- 11. source term ---------------------------------------------------
      geometry_evolution->source_term_step(geometry, dt, *ice_thickness_bc_mask,
                                           surface->mass_flux(), basal_melt_rate);
      geometry_evolution->apply_mass_fluxes(geometry);

      // add removed icebergs to discharge due to calving
      {
        old_H.copy_from(geometry.ice_thickness);
        old_Href.copy_from(geometry.ice_area_specific_volume);

        // the last call has to remove icebergs (the iceberg remover itself is
        // null in this configuration)
        enforce_consistency_of_geometry(geometry, *ice_thickness_bc_mask, nullptr,
                                        beddef->bed_elevation(), sea_level->elevation(), *config,
                                        grid, true);

        bool add_values = true;
        compute_geometry_change(geometry.ice_thickness, geometry.ice_area_specific_volume, old_H,
                                old_Href, add_values, thickness_change_calving, grid);
      }

      H_out.copy_from(geometry.ice_thickness);

      // dump the geometry boundary
      {
        array::AccessScope list{&H_in, &H_flow, &H_calving, &H_out,
                                &geometry.ice_area_specific_volume, &geometry.cell_type,
                                &geometry_evolution->conservation_error(),
                                &geometry_evolution->flux_divergence(),
                                &geometry_evolution->top_surface_mass_balance(),
                                &geometry_evolution->bottom_surface_mass_balance(),
                                &thickness_change_calving, &thickness_change_frontal_melt};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const double dH_flow = H_flow(i, j) - H_in(i, j);
          geometry_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                       << "," << H_in(i, j) << "," << H_flow(i, j) << "," << H_calving(i, j)
                       << "," << H_out(i, j) << "," << geometry.ice_area_specific_volume(i, j)
                       << "," << geometry.cell_type.as_int(i, j) << ","
                       << geometry_evolution->conservation_error()(i, j) << ","
                       << geometry_evolution->flux_divergence()(i, j) << ","
                       << geometry_evolution->top_surface_mass_balance()(i, j) << ","
                       << geometry_evolution->bottom_surface_mass_balance()(i, j) << ","
                       << dH_flow << "," << thickness_change_calving(i, j) << ","
                       << thickness_change_frontal_melt(i, j) << "\n";
        }
      }

      // --- 12. hydrology -----------------------------------------------------
      compute_magnitude(stress_balance->advective_velocity(), sliding_speed);

      W_till_in.copy_from(hydrology->till_water_thickness());
      W_in.copy_from(hydrology->subglacial_water_thickness());

      {
        hydrology::Inputs hinputs;
        hinputs.no_model_mask = nullptr;
        hinputs.geometry = &geometry;
        hinputs.surface_input_rate = nullptr;
        hinputs.basal_melt_rate = &basal_melt_rate;
        hinputs.ice_sliding_speed = &sliding_speed;

        hydrology->update(current_time, dt, hinputs);
      }

      W_till_out.copy_from(hydrology->till_water_thickness());
      W_out.copy_from(hydrology->subglacial_water_thickness());

      // dump the hydrology boundary
      {
        const array::Vector &flux = hydrology->flux();
        array::AccessScope list{&W_till_in, &W_till_out, &W_in, &W_out,
                                &hydrology->overburden_pressure(), &flux, &sliding_speed};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const auto &q = flux(i, j);
          hydrology_csv << step << "," << i << "," << j << "," << grid->x(i) << ","
                        << grid->y(j) << "," << W_till_in(i, j) << "," << W_till_out(i, j)
                        << "," << W_in(i, j) << "," << W_out(i, j) << ","
                        << hydrology->overburden_pressure()(i, j) << "," << q.u << "," << q.v
                        << "," << sliding_speed(i, j) << "\n";
        }
      }

      // --- 13. bed deformation -----------------------------------------------
      // topg_in: bed elevation before the update; load_last: the load used as the
      // reference by this update (the load at the previous update)
      topg_in.copy_from(geometry.bed_elevation);
      {
        array::AccessScope list{&load_last};
        load_last.copy_from(beddef->load_last());
      }

      {
        int topg_state_counter = beddef->bed_elevation().state_counter();

        beddef->update(geometry.ice_thickness, geometry.sea_level_elevation, current_time, dt);

        new_bed_elevation = beddef->bed_elevation().state_counter() != topg_state_counter;
      }

      // topg_out: the bed elevation after the update (note: geometry.bed_elevation
      // still holds the old bed until enforce_consistency_of_geometry() below);
      // load: the time-averaged load over the interval ending at this step, i.e.
      // exactly the load passed to update_impl()
      topg_out.copy_from(beddef->bed_elevation());

      if (new_bed_elevation) {
        enforce_consistency_of_geometry(geometry, *ice_thickness_bc_mask, nullptr,
                                        beddef->bed_elevation(), sea_level->elevation(), *config,
                                        grid, false);
      }

      // dump the bed boundary
      {
        array::AccessScope list{&topg_in, &topg_out, &beddef->uplift(), &load, &load_last};
        load.copy_from(beddef->load());
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          bed_csv << step << "," << i << "," << j << "," << grid->x(i) << "," << grid->y(j)
                  << "," << topg_in(i, j) << "," << topg_out(i, j) << ","
                  << beddef->uplift()(i, j) << "," << load(i, j) << "," << load_last(i, j)
                  << "\n";
        }
      }

      // --- 14. adopt the new time --------------------------------------------
      ctx->time()->step(dt);

      if (updateAtDepth) {
        m_t_TempAge = ctx->time()->current();
        m_dt_TempAge = 0.0;
      }

      // --- full-model summary row --------------------------------------------
      {
        double max_H = 0.0, max_speed = 0.0, max_tauc = 0.0, max_bmelt = 0.0, max_age = 0.0,
               max_w = 0.0, calving_volume = 0.0, frontal_melt_volume = 0.0, bed_max_change = 0.0,
               total_water = 0.0;
        {
          array::AccessScope list{&geometry.ice_thickness, &tauc, &basal_melt_rate,
                                  &age_model->age(), &w3, &thickness_change_calving,
                                  &thickness_change_frontal_melt, &topg_in, &topg_out,
                                  &hydrology->till_water_thickness(),
                                  &hydrology->subglacial_water_thickness(), &velocity2d};
          const double cell_area = grid->dx() * grid->dy();
          for (auto p : grid->points()) {
            const int i = p.i(), j = p.j();
            const double H = geometry.ice_thickness(i, j);
            max_H = std::max(max_H, H);
            max_speed = std::max(max_speed, velocity2d(i, j).magnitude());
            max_tauc = std::max(max_tauc, tauc(i, j));
            max_bmelt = std::max(max_bmelt, std::fabs(basal_melt_rate(i, j)));
            calving_volume += thickness_change_calving(i, j) * cell_area;
            frontal_melt_volume += thickness_change_frontal_melt(i, j) * cell_area;
            bed_max_change =
                std::max(bed_max_change, std::fabs(topg_out(i, j) - topg_in(i, j)));
            total_water += (hydrology->till_water_thickness()(i, j) +
                            hydrology->subglacial_water_thickness()(i, j)) *
                           cell_area;
            const unsigned int ks = grid->kBelowHeight(H);
            const double *aout_ij = age_model->age().get_column(i, j);
            for (unsigned int k = 0; k <= ks; ++k) {
              max_age = std::max(max_age, aout_ij[k]);
              max_w = std::max(max_w, std::fabs(w3.get_column(i, j)[k]));
            }
          }
        }
        max_H = GlobalMax(grid->com, max_H);
        max_speed = GlobalMax(grid->com, max_speed);
        max_tauc = GlobalMax(grid->com, max_tauc);
        max_bmelt = GlobalMax(grid->com, max_bmelt);
        max_age = GlobalMax(grid->com, max_age);
        max_w = GlobalMax(grid->com, max_w);
        calving_volume = GlobalSum(grid->com, calving_volume);
        frontal_melt_volume = GlobalSum(grid->com, frontal_melt_volume);
        bed_max_change = GlobalMax(grid->com, bed_max_change);
        total_water = GlobalSum(grid->com, total_water);

        const double vol = ice_volume(geometry, 0.0);
        const double t_seconds = ctx->time()->current();
        const double t_years = t_seconds / 3.15569259747e7; // 365-day years

        steps_csv << step << "," << t_seconds << "," << t_years << "," << dt << ","
                  << dt_info.reason << "," << vol << "," << max_H << "," << max_speed << ","
                  << max_tauc << "," << max_bmelt << "," << max_age << "," << max_w << ","
                  << calving_volume << "," << frontal_melt_volume << "," << bed_max_change << ","
                  << total_water << "\n";

        std::cout << "  ice volume = " << vol << " m^3, max H = " << max_H
                  << " m, max speed = " << max_speed << " m/s, max tauc = " << max_tauc
                  << " Pa, max bmelt = " << max_bmelt << " m/s, max age = " << max_age
                  << " s, calving volume change = " << calving_volume
                  << " m^3, frontal melt volume change = " << frontal_melt_volume
                  << " m^3, bed max change = " << bed_max_change << " m, total water = "
                  << total_water << " m^3\n";
      }
    }

    steps_csv.close();
    stress_csv.close();
    picard_csv.close();
    basal_csv.close();
    age_csv.close();
    energy_csv.close();
    bmelt_csv.close();
    geometry_csv.close();
    calving_csv.close();
    surface_csv.close();
    hydrology_csv.close();
    bed_csv.close();

    // ------------------------------------------------------------------
    // Validation summaries
    // ------------------------------------------------------------------
    {
      // conservation error (last step)
      double max_cons_error = 0.0;
      {
        array::AccessScope list{&geometry_evolution->conservation_error()};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          max_cons_error =
              std::max(max_cons_error, std::fabs(geometry_evolution->conservation_error()(i, j)));
        }
      }
      max_cons_error = GlobalMax(grid->com, max_cons_error);

      // isostasy relation at the last bed update:
      //   topg_out = topg_in - f * (load - load_last), f = rho_ice/rho_mantle
      double max_bed_residual = 0.0;
      {
        const double f = ice_rho / config->get_number("bed_deformation.mantle_density");
        array::AccessScope list{&topg_in, &topg_out, &load, &load_last};
        for (auto p : grid->points()) {
          const int i = p.i(), j = p.j();
          const double residual =
              std::fabs(topg_out(i, j) - topg_in(i, j) + f * (load(i, j) - load_last(i, j)));
          max_bed_residual = std::max(max_bed_residual, residual);
        }
      }
      max_bed_residual = GlobalMax(grid->com, max_bed_residual);

      std::cout << "FULL-MODEL instrumentation complete.\n"
                << "  max |conservation_error| (last step) = " << max_cons_error << " m\n"
                << "  max |topg_out - topg_in + f*(load - load_last)| = " << max_bed_residual
                << " m (isostasy residual at the last bed update)\n"
                << "  dt_reasons: see " << dumps_dir << "/steps.csv\n"
                << "  calving must be inert on test-F (no ocean cells): see " << dumps_dir
                << "/calving/columns.csv\n";
    }

  } catch (...) {
    handle_fatal_errors(com);
    return 1;
  }

  return 0;
}
